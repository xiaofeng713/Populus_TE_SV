suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(grid); library(scales)
})

PROJECT <- "A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
PKG <- file.path(PROJECT, "Codex_v006/plotting_package_fig5_v002")
OUT <- normalizePath("..", winslash = "/", mustWork = TRUE)
stopifnot(basename(OUT) == "Figure5_v002_Codex")
QA <- file.path(OUT, "qa")
MAP <- file.path(OUT, "data")
read5 <- function(f, ...) fread(file.path(PKG, f), encoding = "UTF-8", ...)
source("A:/Populus_TE/10_Scripts/TE/palette.R")
GROUP <- names(te_palette)[seq_len(8L)]
TE <- c(te_palette[GROUP], none = "#FFFFFF", unresolved = "#B3B3B3")
POS <- c("exon", "intron", "promoter", "downstream", "distal")
POSLAB <- c("Exon", "Intron", "Promoter", "Downstream", "Distal")
POSCOL <- setNames(c("#202020", "#5B5B5B", "#909090", "#BBBBBB", "#E8E8E8"), POS)
DIV <- col_numeric(c("#2D6A8F", "#F7F7F7", "#A6432B"), c(-4, 4))
OUTDIR <- file.path(OUT, "panels")
GROUPSHORT <- setNames(c("Gypsy", "Copia", "Other LTR", "Helitron", "TIR", "LINE",
                         "SINE", "Unclassified"), GROUP)
SV <- c(CXSV = "C", DEL = "D", INS = "I", INV = "V", multi = "M", none = "-",
        reference_baseline = "R", unknown = "?")
SIZE <- 1.93
PT <- 5.4
th <- theme_classic(base_family = "Arial", base_size = 6.2) +
  theme(axis.text = element_text(size = 5.5, colour = "#191919"),
        axis.title = element_text(size = 6.0, colour = "#191919"),
        axis.line = element_line(linewidth = .25, colour = "#222222"),
        axis.ticks = element_line(linewidth = .23),
        axis.ticks.length = unit(1.3, "pt"),
        plot.margin = margin(2, 3, 2, 2, "pt"),
        legend.title = element_blank(),
        legend.text = element_text(size = PT),
        strip.background = element_blank(),
        strip.text = element_text(size = 6.2, face = "bold", colour = "#171717"),
        panel.grid = element_blank())
title_th <- theme(plot.title.position = "plot",
                  plot.title = element_text(family = "Arial", size = 8, face = "bold",
                         hjust = 0, margin = margin(2, 0, 3, 0, "pt")))
tag <- function(p, x) {
  if (inherits(p, "patchwork"))
    return(p + plot_annotation(title = x, theme = title_th +
        theme(plot.margin = margin(0, 0, 0, 0, "pt"))))
  p + labs(title = x) + title_th +
    theme(plot.title = element_text(margin = margin(0, 0, 3, 0, "pt")))
}
lumink <- function(hex) {
  rgb <- col2rgb(hex) / 255
  linear <- ifelse(rgb < .04045, rgb / 12.92, ((rgb + .055) / 1.055)^2.4)
  ifelse(colSums(linear * c(.2126, .7152, .0722)) >= .179, "#111111", "#FFFFFF")
}
build <- function(p) ggplot_build(p)$data
draw_n <- function(p, i) nrow(build(p)[[i]])
font <- function() list(size = SIZE, family = "Arial")
state_glyph <- function(d) {
  if (any(!d$sv_class %in% names(SV))) stop("Unexpected SV state")
  g <- unname(SV[d$sv_class])
  incomplete <- !d$sv_state_complete & d$sv_class != "reference_baseline"
  g[incomplete & d$n_carried_records == 0L] <- "?"
  g[incomplete & d$n_carried_records > 0L] <- paste0(g[incomplete & d$n_carried_records > 0L], "?")
  g
}
save_plot <- function(p, name, w, h, dir = OUTDIR) {
  pdf <- file.path(dir, paste0(name, ".pdf"))
  png <- file.path(dir, paste0(name, ".png"))
  ggsave(pdf, p, width = w, height = h, units = "mm", device = cairo_pdf,
         family = "Arial", bg = "white")
  ggsave(png, p, width = w, height = h, units = "mm", dpi = 400,
         device = ragg::agg_png, bg = "white")
}
save_panel <- function(p, name, w, h) {
  saveRDS(p, file.path(OUTDIR, paste0(name, ".rds")))
  save_plot(p, name, w, h)
}
H <- c(A = 88, B = 88, C = 74, D = 74, E = 68, Z = 18)
W <- c(A = 140, B = 64, C = 102, D = 102, E = 210, Z = 210)
COMP <- c("TE_supported", "no_detected_TE_support")
ALLSC <- c(COMP, "all_SV", "TE_status_unassessed")
SCLAB <- c(TE_supported = "TE supported",
           no_detected_TE_support = "No detected TE support",
           all_SV = "All SV records", TE_status_unassessed = "TE status unassessed")
SCCOL <- c(TE_supported = "#161616", no_detected_TE_support = "#6E6E6E",
           all_SV = "#505050", TE_status_unassessed = "#888888")
SCLTY <- c(TE_supported = "solid", no_detected_TE_support = "42",
           all_SV = "13", TE_status_unassessed = "62")
