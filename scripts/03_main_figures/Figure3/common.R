# Figure 3 (v003) shared definitions
#
# DATA PROVENANCE
#   Every table is read from Codex_v003/pkg_ascii/, a byte-identical mirror of
#   Codex_v003/绘图交接包/. The mirror exists only because R on this machine runs
#   under a non-UTF-8 locale and cannot open the Chinese file names; each copied
#   file was verified against the SHA256 in the package MANIFEST.tsv
#   (see pkg_ascii/_MIRROR_MAP.tsv). No value is recomputed here.
#
# COLOURS (all taken from approved figures, none invented)
#   structural classes : plan.md section 11 sequential blue ramp; unresolved grey
#                        changed to #E5E5E5 as approved.
#   TE groups          : Figure 1 palette. Figure 1 splits LTR into Gypsy /
#                        Copia / Other LTR; Figure 3 merges them, so LTR takes
#                        the generic Other-LTR purple #564D86 (user, 2026-11-09).
#                        Caulimovirus has no Figure 1 colour; #8C6D31 approved
#                        2026-11-09. ambiguous is not drawn (289 bp / 4 records).
#   SV types           : Figure 2 palette.
#   INS_replacement    : lighter tint of the Figure 2 INS orange (sub-branch).

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})

PKG <- Sys.getenv("FIG3_PKG",
  "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/Codex_v003/pkg_ascii")
OUT <- Sys.getenv("FIG3_OUT",
  "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/03_Figures/Figure3_v003")
PDIR <- file.path(OUT, "panels")
dir.create(PDIR, showWarnings = FALSE, recursive = TRUE)

# every panel keeps its own legend: the assembled figure places the panels side
# by side and does not share keys, so a panel rendered on its own looks the same
# as it does in the composite

FILES <- c(
  class_totals   = "class_totals.tsv",
  class_by_type  = "class_by_sv_type.tsv",
  te_group       = "te_group_totals.tsv",
  windows        = "window_counts_long.tsv",
  material       = "material_class_long.tsv",
  content        = "content_enrichment.tsv",
  bp_summary     = "breakpoint_summary.tsv",
  bp_threshold   = "breakpoint_thresholds.tsv",
  bp_inside      = "breakpoint_inside.tsv",
  bp_ecdf        = "breakpoint_ecdf.tsv",
  case_meta      = "case_metadata.tsv",
  case_aln       = "case_alignment_segments.tsv",
  case_te        = "case_te_support.tsv",
  ref_sens       = "reference_sensitivity.tsv",
  thr_sens       = "threshold_sensitivity.tsv",
  species        = "species_order.tsv",
  class_names    = "class_names.tsv"
)

read_pkg <- function(key) {
  f <- file.path(PKG, FILES[[key]])
  if (!file.exists(f)) stop("missing package table: ", f)
  fread(f, sep = "\t", encoding = "UTF-8")
}

# ---------------- palettes ----------------
CLASS_COL <- c(
  single_element_boundary = "#0B2E52",
  partial_element         = "#3D6E9E",
  multi_element_segment   = "#7FA3C4",
  te_within_larger_event  = "#B7CBDD",
  no_qualifying_element   = "#E8EEF4",
  unresolved              = "#E5E5E5"
)

TE_COL <- c(
  LTR                    = "#564D86",
  LINE                   = "#E48D86",
  SINE                   = "#96D7B9",
  Helitron               = "#07B292",
  `Other DNA transposon` = "#56B2C7",
  `Unclassified TE`      = "#CCCCCC",
  Caulimovirus           = "#8C6D31"
)

SV_COL <- c(DEL = "#C0392B", INS = "#E67E22", CXSV = "#7F8C8D", INV = "#2C5985",
            INS_replacement = "#F1A94E")

# ---------------- orders and labels ----------------
CLASS_ORDER <- c("single_element_boundary", "partial_element",
                 "multi_element_segment", "te_within_larger_event",
                 "no_qualifying_element")

CLASS_LAB <- c(
  single_element_boundary = "Single-element boundary",
  partial_element         = "Partial-element change",
  multi_element_segment   = "Multi-element segment",
  te_within_larger_event  = "TE within larger interval",
  no_qualifying_element   = "No element passing criterion",
  unresolved              = "Unresolved"
)
CLASS_LAB_SHORT <- c(
  single_element_boundary = "Single-element",
  partial_element         = "Partial-element",
  multi_element_segment   = "Multi-element",
  te_within_larger_event  = "TE in larger interval",
  no_qualifying_element   = "No qualifying element",
  unresolved              = "Unresolved"
)

GROUP_ORDER <- c("LTR", "LINE", "SINE", "Helitron", "Other DNA transposon",
                 "Unclassified TE")

SV_ORDER <- c("DEL", "CXSV", "INS", "INS_replacement")
SV_LAB <- c(DEL = "DEL", CXSV = "CXSV", INS = "INS", INS_replacement = "INS (replacement)")

# the breakpoint tables carry five branches (INV has breakpoints but no
# differential sequence), so they need their own order and labels
SV5_ORDER <- c("DEL", "CXSV", "INS", "INS_replacement", "INV")
SV5_LAB <- c(DEL = "DEL", CXSV = "CXSV", INS = "INS (pure)",
             INS_replacement = "INS (replacement)", INV = "INV")

# ---------------- theme ----------------
th <- theme_classic(base_size = 7, base_family = "sans") +
  theme(
    axis.line         = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks        = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks.length = unit(1.2, "pt"),
    axis.text         = element_text(size = 6, colour = "black"),
    axis.title        = element_text(size = 6.4, colour = "black"),
    strip.background  = element_blank(),
    strip.text        = element_text(size = 6.2, colour = "black"),
    # "plot" instead of the default "panel": every panel letter then starts at
    # the left edge of its cell, so the letters line up down the composite
    # figure even where the width of the y-axis labels differs (A, C and E).
    plot.title.position   = "plot",
    plot.title        = element_text(size = 7.4, face = "bold", hjust = 0,
                                     margin = margin(b = 2)),
    plot.subtitle     = element_text(size = 5.8, colour = "grey25", hjust = 0,
                                     margin = margin(b = 2)),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 5.6),
    legend.key.size   = unit(7, "pt"),
    legend.margin     = margin(0, 0, 0, 0),
    plot.margin       = margin(2, 3, 2, 2, "pt"),
    panel.grid        = element_blank()
  )

# ---------------- helpers ----------------
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)

# ---------------- input guards (PLOT-006) ----------------
# Cheap assertions so that a future table with renamed columns, an unexpected
# class label, or a merge that silently drops rows fails loudly instead of
# producing a quietly wrong panel.
need_cols <- function(d, cols, what) {
  miss <- setdiff(cols, names(d))
  if (length(miss))
    stop(sprintf("%s is missing column(s): %s", what, paste(miss, collapse = ", ")))
  invisible(TRUE)
}

need_levels <- function(x, allowed, what) {
  bad <- setdiff(unique(as.character(x)), allowed)
  if (length(bad))
    stop(sprintf("%s has unknown value(s): %s", what, paste(bad, collapse = ", ")))
  invisible(TRUE)
}

need_same_rows <- function(before, after, what) {
  if (before != after)
    stop(sprintf("%s: merge changed the row count (%d -> %d)", what, before, after))
  invisible(TRUE)
}

# patchwork puts a default 5.5 pt margin around an assembled plot, which pushes
# the panel letter about 2 mm right of where a single ggplot puts it - so in the
# composite the letters of the patchwork panels (A, D, F, G) sat further from the
# cell edge than those of B, C and E. Dropping that margin lines every letter up
# on the same left edge.
flush_assembly <- function(p) {
  p + plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0, "pt")))
}

save_panel <- function(p, name, width, height) {
  ggsave(file.path(PDIR, paste0(name, ".png")), p, width = width, height = height,
         units = "mm", dpi = 400, device = ragg::agg_png, bg = "white")
  ggsave(file.path(PDIR, paste0(name, ".pdf")), p, width = width, height = height,
         units = "mm", device = cairo_pdf, bg = "white")
  # keep the plot object so compose_figure.R can assemble the panels with
  # patchwork, which aligns the panel areas exactly - stitching exported PNGs
  # cannot do that
  odir <- file.path(OUT, "objects")
  dir.create(odir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(p, file.path(odir, paste0(name, ".rds")))
  cat("saved", name, sprintf("(%.0f x %.0f mm)\n", width, height))
}

# species display order: use row order (the top_to_bottom column skips value 5,
# so the number itself is not usable as a rank)
read_species <- function() {
  d <- read_pkg("species")
  d[, rank := seq_len(.N)]
  d[]
}
