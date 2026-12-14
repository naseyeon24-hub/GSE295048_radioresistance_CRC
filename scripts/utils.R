PAL_LINE   <- c(HCT116 = "#1b6ca8", SW480 = "#d1495b")
PAL_STATUS <- c(Parental = "#8d99ae", Radioresistant = "#c1121f")
PAL_DIR    <- c(Up = "#c1121f", Down = "#1d4e89", NS = "grey75")
FDR_CUT <- 0.05; LFC_CUT <- 1
theme_pub <- function(base = 10) ggplot2::theme_bw(base_size = base) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold", size = base + 1),
                 legend.key.size = ggplot2::unit(0.4, "cm"))
save_fig <- function(g, name, w, h) {
  ggplot2::ggsave(file.path("results/figures", paste0(name, ".pdf")), g, width = w, height = h)
  ggplot2::ggsave(file.path("results/figures", paste0(name, ".png")), g, width = w, height = h, dpi = 300)
}
