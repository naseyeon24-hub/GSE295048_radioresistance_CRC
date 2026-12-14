#!/usr/bin/env Rscript
# Differential expression (radioresistant vs parental) with limma-trend on log2(FPKM+1).
suppressPackageStartupMessages({library(limma); library(data.table); library(ggplot2); library(ggrepel); library(pheatmap)})
setwd(normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "..")))
source("scripts/utils.R")

d <- readRDS("data/processed/expr.rds"); logm <- d$logm; s <- d$samples
grp <- factor(s$group, levels = c("HCT116_P","HCT116_R","SW480_P","SW480_R"))
design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
cm <- makeContrasts(
  HCT116     = HCT116_R - HCT116_P,
  SW480      = SW480_R - SW480_P,
  Shared     = ((HCT116_R - HCT116_P) + (SW480_R - SW480_P)) / 2,
  Interaction = (SW480_R - SW480_P) - (HCT116_R - HCT116_P),
  levels = design)
fit <- lmFit(logm, design)
fit2 <- eBayes(contrasts.fit(fit, cm), trend = TRUE, robust = TRUE)
saveRDS(fit2, "data/processed/limma_fit.rds")

grp_mean <- sapply(levels(grp), function(g) rowMeans(logm[, grp == g, drop=FALSE]))
tab <- function(coef) {
  t <- as.data.table(topTable(fit2, coef = coef, number = Inf, sort.by = "none"), keep.rownames = "gene")
  t[, direction := fifelse(adj.P.Val < FDR_CUT & logFC >=  LFC_CUT, "Up",
                   fifelse(adj.P.Val < FDR_CUT & logFC <= -LFC_CUT, "Down", "NS"))]
  t[]
}
res <- lapply(c("HCT116","SW480","Shared","Interaction"), tab); names(res) <- c("HCT116","SW480","Shared","Interaction")
for (cl in c("HCT116","SW480")) {
  r <- res[[cl]]
  r[, `:=`(mean_log2_parental = grp_mean[gene, paste0(cl, "_P")], mean_log2_resistant = grp_mean[gene, paste0(cl, "_R")])]
  setorder(r, P.Value)
  fwrite(r, sprintf("results/tables/Table_S2_DE_%s_resistant_vs_parental.csv", cl))
}

# consensus genes: significant in both lines in the same direction
m <- merge(res$HCT116[, .(gene, logFC_HCT116 = logFC, FDR_HCT116 = adj.P.Val, dir_HCT116 = direction)],
           res$SW480[,  .(gene, logFC_SW480  = logFC, FDR_SW480  = adj.P.Val, dir_SW480  = direction)], by = "gene")
m <- merge(m, res$Shared[, .(gene, logFC_shared = logFC, FDR_shared = adj.P.Val)], by = "gene")
m <- merge(m, res$Interaction[, .(gene, FDR_interaction = adj.P.Val)], by = "gene")
m[, consensus := fifelse(dir_HCT116 == "Up" & dir_SW480 == "Up", "Up",
                 fifelse(dir_HCT116 == "Down" & dir_SW480 == "Down", "Down", "No"))]
cons <- m[consensus != "No"][order(consensus, -abs(logFC_shared))]
fwrite(cons, "results/tables/Table_1_consensus_DEGs.csv")
fwrite(m[order(FDR_shared)], "results/tables/Table_S3_combined_DE_both_lines.csv")

summ <- rbindlist(lapply(c("HCT116","SW480"), function(cl) res[[cl]][, .N, by = direction][, contrast := cl]))
summ <- rbind(summ, data.table(direction = c("Up","Down"), N = c(sum(cons$consensus=="Up"), sum(cons$consensus=="Down")), contrast = "Consensus"))
fwrite(dcast(summ, contrast ~ direction, value.var = "N", fill = 0), "results/tables/DEG_summary.csv")
r_cor <- cor(m$logFC_HCT116, m$logFC_SW480)
writeLines(c(sprintf("expressed_genes\t%d", nrow(logm)), sprintf("pearson_r_logFC_between_lines\t%.3f", r_cor),
             sprintf("discordant_sig_genes\t%d", m[(dir_HCT116=="Up" & dir_SW480=="Down") | (dir_HCT116=="Down" & dir_SW480=="Up"), .N])),
           "results/tables/key_numbers.tsv")

# ---- Figures ----
volcano <- function(r, title) {
  r <- copy(r); r[, nlp := -log10(P.Value)]
  lab <- rbind(r[direction == "Up"][order(P.Value)][1:min(.N, 12)], r[direction == "Down"][order(P.Value)][1:min(.N, 12)])
  nU <- sum(r$direction == "Up"); nD <- sum(r$direction == "Down")
  ggplot(r, aes(logFC, nlp, colour = direction)) + geom_point(size = 0.7, alpha = 0.7) +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = 2, linewidth = 0.3) +
    geom_text_repel(data = lab, aes(label = gene), size = 2.6, max.overlaps = 40, show.legend = FALSE, segment.size = 0.2) +
    scale_colour_manual(values = PAL_DIR, labels = c(Down = sprintf("Down (%d)", nD), NS = "NS", Up = sprintf("Up (%d)", nU))) +
    labs(x = expression(log[2]~"fold change (resistant / parental)"), y = expression(-log[10]~italic(P)), colour = NULL, title = title) +
    theme_pub() + theme(legend.position = "top")
}
save_fig(volcano(res$HCT116, "HCT116R vs HCT116"), "Fig2A_volcano_HCT116", 5, 5)
save_fig(volcano(res$SW480,  "SW480R vs SW480"),  "Fig2B_volcano_SW480",  5, 5)

m[, cls := fifelse(consensus == "Up", "Up in both", fifelse(consensus == "Down", "Down in both",
           fifelse(dir_HCT116 != "NS" | dir_SW480 != "NS", "Significant in one", "NS")))]
m[, cls := factor(cls, levels = c("NS","Significant in one","Up in both","Down in both"))]
labc <- cons[order(-abs(logFC_shared))][1:min(.N, 20)]
g <- ggplot(m[order(cls)], aes(logFC_HCT116, logFC_SW480, colour = cls)) +
  geom_hline(yintercept = 0, linewidth = 0.3) + geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_point(size = 0.7, alpha = 0.75) +
  geom_text_repel(data = merge(labc, m[, .(gene, cls)], by = "gene"), aes(label = gene), size = 2.5, max.overlaps = 50, show.legend = FALSE, segment.size = 0.2) +
  scale_colour_manual(values = c(NS = "grey85", `Significant in one` = "grey55", `Up in both` = "#c1121f", `Down in both` = "#1d4e89")) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5, size = 3.2, label = sprintf("Pearson r = %.2f", r_cor)) +
  labs(x = expression(log[2]~FC~"HCT116R/HCT116"), y = expression(log[2]~FC~"SW480R/SW480"), colour = NULL,
       title = "Concordance of radioresistance signatures") + theme_pub() + theme(legend.position = "top")
save_fig(g, "Fig2C_logFC_concordance", 5.5, 5.5)

# heatmap of consensus DEGs (z-scored within each cell line)
if (nrow(cons) > 1) {
  top <- cons[order(-abs(logFC_shared))][1:min(.N, 60)]$gene
  z <- do.call(cbind, lapply(c("HCT116","SW480"), function(cl) {
    ss <- s$sample[s$cell_line == cl]; x <- logm[top, ss, drop=FALSE]; t(scale(t(x))) }))
  ord <- c(s$sample[s$group=="HCT116_P"], s$sample[s$group=="HCT116_R"], s$sample[s$group=="SW480_P"], s$sample[s$group=="SW480_R"])
  z <- z[, ord]
  ann <- data.frame(Cell_line = s$cell_line, Status = s$status, row.names = s$sample)
  rann <- data.frame(Consensus = cons[match(top, gene)]$consensus, row.names = top)
  for (ext in c("pdf","png")) pheatmap(z, cluster_cols = FALSE, annotation_col = ann, annotation_row = rann,
      annotation_colors = list(Cell_line = PAL_LINE, Status = PAL_STATUS, Consensus = c(Up = "#c1121f", Down = "#1d4e89")),
      color = colorRampPalette(c("#1d4e89","white","#c1121f"))(101), breaks = seq(-2, 2, length.out = 102),
      gaps_col = c(3, 6, 9), fontsize_row = 6.5, fontsize_col = 8, show_colnames = TRUE,
      main = sprintf("Consensus DEGs (top %d by shared |log2FC|)", length(top)),
      filename = sprintf("results/figures/Fig2D_consensus_heatmap.%s", ext), width = 6.5, height = 9)
}
message("DE done"); print(dcast(summ, contrast ~ direction, value.var = "N", fill = 0)); message(sprintf("r=%.3f", r_cor))
