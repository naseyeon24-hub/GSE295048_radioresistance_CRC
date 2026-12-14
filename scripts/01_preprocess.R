#!/usr/bin/env Rscript
# Build sample sheet, log2-transform FPKM, filter low-expression genes, QC (PCA, correlation).
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(pheatmap); library(ggrepel)})
setwd(here_dir <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "..")))
source("scripts/utils.R")

fp <- fread("data/raw/GSE295048_all_samples_FPKM.csv.gz", encoding = "UTF-8")
setnames(fp, 1, "st_gene_id")
smp_cols <- grep("^fpkm_", names(fp), value = TRUE)
# The deposited CSV contains 20 malformed rows in which free-text gene annotations
# spilled into the value columns; drop any row whose FPKM values are not all numeric.
n_raw <- nrow(fp)
fp[, (smp_cols) := lapply(.SD, function(x) suppressWarnings(as.numeric(x))), .SDcols = smp_cols]
fp <- fp[complete.cases(fp[, ..smp_cols])]
message(sprintf("Dropped %d malformed rows", n_raw - nrow(fp)))
fp <- fp[!is.na(gene_symbol) & gene_symbol != "" & gene_symbol != "NA"]
# collapse duplicated symbols: keep the row with the highest mean FPKM
fp[, mean_fpkm := rowMeans(.SD), .SDcols = smp_cols]
setorder(fp, gene_symbol, -mean_fpkm)
fp <- fp[!duplicated(gene_symbol)]

mat <- as.matrix(fp[, ..smp_cols]); rownames(mat) <- fp$gene_symbol
colnames(mat) <- sub("^fpkm_", "", colnames(mat))

samples <- data.table(sample = colnames(mat))
samples[, cell_line := sub("R?_[0-9]+$", "", sample)]
samples[, status := ifelse(grepl("R_[0-9]+$", sample), "Radioresistant", "Parental")]
samples[, replicate := sub(".*_", "", sample)]
samples[, group := paste0(cell_line, "_", ifelse(status == "Parental", "P", "R"))]
# GEO accessions from series matrix (titles map 1:1)
sm <- readLines(gzfile("data/raw/GSE295048_series_matrix.txt.gz"))
tt <- scan(text = sub("^!Sample_title\t", "", grep("^!Sample_title", sm, value=TRUE)), what="", sep="\t", quiet=TRUE)
gs <- scan(text = sub("^!Sample_geo_accession\t", "", grep("^!Sample_geo_accession", sm, value=TRUE)), what="", sep="\t", quiet=TRUE)
key <- data.table(gsm = gs,
                  sample = paste0(sub(" .*", "", tt), ifelse(grepl("radioresistant", tt), "R", ""), "_", sub(".* ", "", tt)))
samples <- merge(samples, key, by = "sample", all.x = TRUE)
samples <- samples[match(colnames(mat), sample)]
stopifnot(!anyNA(samples$gsm))
samples[, group := factor(group, levels = c("HCT116_P","HCT116_R","SW480_P","SW480_R"))]

# expression filter: FPKM >= 1 in all 3 replicates of at least one group
keep <- Reduce(`|`, lapply(split(samples$sample, samples$group), function(s) rowSums(mat[, s, drop=FALSE] >= 1) == length(s)))
logm <- log2(mat[keep, ] + 1)
message(sprintf("Genes: %d total, %d expressed after filtering", nrow(mat), nrow(logm)))

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
fwrite(samples, "data/processed/sample_sheet.csv")
saveRDS(list(logm = logm, samples = as.data.frame(samples), n_total = nrow(mat)), "data/processed/expr.rds")
fwrite(samples, "results/tables/Table_S1_sample_sheet.csv")

# PCA
pc <- prcomp(t(logm[order(-apply(logm, 1, var))[1:2000], ]), scale. = FALSE)
ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pdt <- cbind(samples, PC1 = pc$x[,1], PC2 = pc$x[,2])
g <- ggplot(pdt, aes(PC1, PC2, colour = cell_line, shape = status)) +
  geom_point(size = 3.5) + geom_text_repel(aes(label = sample), size = 2.8, show.legend = FALSE) +
  scale_colour_manual(values = PAL_LINE) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), colour = "Cell line", shape = "Status",
       title = "PCA of top 2,000 variable genes") + theme_pub()
save_fig(g, "Fig1A_PCA", 5.5, 4.5)

# within-cell-line PCA
for (cl in c("HCT116","SW480")) {
  s <- samples[cell_line == cl]$sample; x <- logm[, s]
  p2 <- prcomp(t(x[order(-apply(x, 1, var))[1:2000], ])); v2 <- round(100*p2$sdev^2/sum(p2$sdev^2),1)
  d2 <- cbind(samples[cell_line == cl], PC1 = p2$x[,1], PC2 = p2$x[,2])
  g2 <- ggplot(d2, aes(PC1, PC2, colour = status)) + geom_point(size = 3.5) +
    geom_text_repel(aes(label = sample), size = 2.8, show.legend = FALSE) + scale_colour_manual(values = PAL_STATUS) +
    labs(x = sprintf("PC1 (%.1f%%)", v2[1]), y = sprintf("PC2 (%.1f%%)", v2[2]), colour = NULL, title = cl) + theme_pub()
  save_fig(g2, paste0("FigS1_PCA_", cl), 4.5, 3.8)
}

# sample correlation heatmap
cm <- cor(logm, method = "pearson")
ann <- data.frame(Cell_line = samples$cell_line, Status = samples$status, row.names = samples$sample)
for (ext in c("pdf","png")) {
  pheatmap(cm, annotation_col = ann, annotation_row = ann, display_numbers = FALSE,
           annotation_colors = list(Cell_line = PAL_LINE, Status = PAL_STATUS),
           color = colorRampPalette(c("#f7fbff","#6baed6","#08306b"))(100),
           main = "Pearson correlation (log2 FPKM+1)", fontsize = 8,
           filename = sprintf("results/figures/Fig1B_sample_correlation.%s", ext), width = 6.5, height = 5.5)
}
