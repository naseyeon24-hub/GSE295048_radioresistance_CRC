#!/usr/bin/env Rscript
# Pre-ranked GSEA (fgsea) on limma moderated t-statistics: MSigDB Hallmark and Reactome.
suppressPackageStartupMessages({library(limma); library(fgsea); library(msigdbr); library(data.table); library(ggplot2)})
setwd(normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "..")))
source("scripts/utils.R")
Sys.setenv(TMPDIR = file.path(getwd(), "data/processed")); set.seed(42)

fit2 <- readRDS("data/processed/limma_fit.rds")
get_sets <- function(coll, sub = NULL) {
  m <- if (is.null(sub)) msigdbr(species = "Homo sapiens", collection = coll) else msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub)
  split(m$gene_symbol, m$gs_name)
}
sets <- list(Hallmark = get_sets("H"), Reactome = get_sets("C2", "CP:REACTOME"))

all <- list()
for (cl in c("HCT116","SW480","Shared")) {
  stat <- topTable(fit2, coef = cl, number = Inf, sort.by = "none")$t; names(stat) <- rownames(fit2)
  stat <- sort(stat, decreasing = TRUE)
  for (db in names(sets)) {
    r <- fgsea(sets[[db]], stat, minSize = 15, maxSize = 500, eps = 0)
    r[, `:=`(contrast = cl, collection = db, leadingEdge = vapply(leadingEdge, paste, "", collapse = ";"))]
    all[[paste(cl, db)]] <- r
  }
}
res <- rbindlist(all); setorder(res, contrast, collection, padj)
fwrite(res, "results/tables/Table_S4_GSEA_Hallmark_Reactome.csv")

# Hallmark NES dot plot, both cell lines
h <- res[collection == "Hallmark" & contrast %in% c("HCT116","SW480")]
keep <- h[, .(minp = min(padj)), by = pathway][minp < 0.05]$pathway
h <- h[pathway %in% keep]
# order by divergence between lines (SW480 NES - HCT116 NES)
ordp <- dcast(h, pathway ~ contrast, value.var = "NES")[order(SW480 - HCT116)]$pathway
h[, pathway := factor(sub("^HALLMARK_", "", pathway), levels = sub("^HALLMARK_", "", ordp))]
h[, sig := padj < 0.05]
g <- ggplot(h, aes(contrast, pathway)) +
  geom_point(aes(size = -log10(padj), fill = NES, alpha = sig), shape = 21, colour = "grey30") +
  scale_fill_gradient2(low = "#1d4e89", mid = "white", high = "#c1121f", midpoint = 0) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.25), guide = "none") +
  scale_size_continuous(range = c(1.5, 6), name = expression(-log[10]~FDR)) +
  labs(x = NULL, y = NULL, title = "Hallmark GSEA: resistant vs parental") + theme_pub(9)
save_fig(g, "Fig3A_GSEA_Hallmark", 5.2, max(3.5, 0.22 * length(keep) + 1.5))

# Shared (average) contrast: top Reactome pathways
r <- res[collection == "Reactome" & contrast == "Shared" & padj < 0.05]
r <- rbind(r[NES > 0][order(padj)][1:min(.N, 10)], r[NES < 0][order(padj)][1:min(.N, 10)])
if (nrow(r)) {
  r[, lab := substr(gsub("_", " ", sub("^REACTOME_", "", pathway)), 1, 60)]
  r[, lab := factor(lab, levels = lab[order(NES)])]
  g2 <- ggplot(r, aes(NES, lab, fill = NES > 0)) + geom_col(width = 0.7) +
    scale_fill_manual(values = c(`TRUE` = "#c1121f", `FALSE` = "#1d4e89"), guide = "none") +
    labs(x = "Normalized enrichment score", y = NULL, title = "Reactome GSEA (shared contrast)") + theme_pub(8)
  save_fig(g2, "Fig3B_GSEA_Reactome_shared", 7, 5)
}
print(res[collection == "Hallmark" & padj < 0.05, .(contrast, pathway, NES = round(NES,2), padj = signif(padj,2))][order(contrast, -NES)])
hn <- dcast(res[collection == "Hallmark" & contrast %in% c("HCT116","SW480")], pathway ~ contrast, value.var = "NES")
cat(sprintf("hallmark_NES_pearson_r_between_lines\t%.3f\n", cor(hn$HCT116, hn$SW480)), file = "results/tables/key_numbers.tsv", append = TRUE)
