# Figure 4 (v002) shared definitions
#
# DATA PROVENANCE
#   All tables are read from Codex_v004/plotting_package/ (ASCII path, no mirror
#   needed). Nothing is recomputed here: no re-filtering, no re-weighting, no
#   re-testing. Every share, effect, q value and consistency fraction is read
#   from a delivered column.
#
# COLOURS (none invented)
#   display_group : Figure 1 fixed palette, 10_Scripts/TE/palette.R
#   effect scale  : Figure 3 approved diverging scale
#                   (panel_D_te_group.R: low #2D6A8F, mid #F7F7F7, high #A6432B)
#   state greys   : #E5E5E5 is the approved unresolved grey; #BFBFBF is one
#                   neutral step darker. No new hue is introduced.

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(scales); library(grid)
})

PKG <- Sys.getenv("FIG4_PKG", normalizePath("../data", winslash = "/"))
OUT <- Sys.getenv("FIG4_OUT", normalizePath("..", winslash = "/"))
if (grepl("(^|/)(Figure4_v001|round-001)(/|$)", gsub("\\\\", "/", OUT),
          ignore.case = TRUE)) stop("FIG4_OUT points to a protected prior revision")
PDIR <- file.path(OUT, "panels")
ODIR <- file.path(OUT, "objects")
dir.create(PDIR, showWarnings = FALSE, recursive = TRUE)
dir.create(ODIR, showWarnings = FALSE, recursive = TRUE)

rd <- function(f) {
  p <- file.path(PKG, f)
  if (!file.exists(p)) stop("missing package table: ", p)
  fread(p, sep = "\t", encoding = "UTF-8")
}

# ---------------- palettes ----------------
GROUP_ORDER <- c("Gypsy", "Copia", "Other LTR", "Helitron",
                 "TIR", "LINE", "SINE", "Unclassified")
GROUP_COL <- c(
  Gypsy        = "#378DBE",
  Copia        = "#DD3125",
  `Other LTR`  = "#564D86",
  Helitron     = "#07B292",
  TIR          = "#F88302",
  LINE         = "#56B2C7",
  SINE         = "#96D7B9",
  Unclassified = "#CCCCCC"
)

DIV_LOW  <- "#2D6A8F"
DIV_MID  <- "#F7F7F7"
DIV_HIGH <- "#A6432B"
DIV_LIM  <- 4
DIV_FUN  <- scales::col_numeric(c(DIV_LOW, DIV_MID, DIV_HIGH),
                                domain = c(-DIV_LIM, DIV_LIM))

STATE_GREY  <- "#E5E5E5"   # zero observed
STATE_GREY2 <- "#BFBFBF"   # not evaluable
STATE_INK   <- "#5F5E5A"
SUPPORT_MAX <- 2.5e7
SUPPORT_STROKE <- 0.10
SUPPORT_BREAKS <- c(1e4, 1e5, 1e6, 1e7)
SUPPORT_LABELS <- c("10 kb", "100 kb", "1 Mb", "10 Mb")
support_size <- function() {
  # A positive size floor and a log1p input keep low-support models visible.
  # scale_size maps sqrt(rescaled transformed bp) to the diameter interval.
  trans <- scales::new_transform("log1p_support_bp",
    transform = function(x) log1p(x / 1e4),
    inverse = function(x) 1e4 * expm1(x), domain = c(0, Inf))
  scale_size_continuous(limits = c(0, SUPPORT_MAX), range = c(0.55, 2.05),
    breaks = SUPPORT_BREAKS, labels = SUPPORT_LABELS, transform = trans,
    guide = "none")
}
guard_support <- function(bp) stopifnot(all(is.finite(bp) & bp >= 0 & bp <= SUPPORT_MAX))
OUTSIDE_STYLE <- list(shape = 21, fill = "#222222", colour = "white",
                      size = 0.74, stroke = 0.21)

# ---------------- orders and labels ----------------
CLASS_ORDER <- c("single_element_boundary", "partial_element",
                 "multi_element_segment", "te_within_larger_event")
CLASS_CODE <- c(single_element_boundary = "SEB", partial_element = "PE",
                multi_element_segment = "MES", te_within_larger_event = "TWL")
CLASS_FULL <- c(
  single_element_boundary = "single-element boundary",
  partial_element         = "partial element",
  multi_element_segment   = "multi-element segment",
  te_within_larger_event  = "TE within a larger event"
)

# ---------------- helpers ----------------
clip_div <- function(x) pmin(pmax(x, -DIV_LIM), DIV_LIM)
div_col  <- function(x) DIV_FUN(clip_div(x))

fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)

# perceived lightness of a hex fill, used to pick black or white label ink
lum <- function(hex) {
  m <- grDevices::col2rgb(hex)
  as.numeric(0.299 * m[1, ] + 0.587 * m[2, ] + 0.114 * m[3, ]) / 255
}

# three-state cell decoration used by C and E
#   fill  : hex for geom_tile
#   state : "finite" / "zero" / "na" -- the mark is drawn with a shape or a
#           segment, never with a non-ASCII character (the machine runs under
#           LC_CTYPE=C and multi-byte glyphs have rendered as mojibake before)
#   star  : inference mark, upper-right corner (C only)
decorate <- function(dt, effect_col = "log2_ratio", q_col = "q",
                     outside_col = "outside", reason_col = "reason") {
  dt[, state := fifelse(get(reason_col) == "zero_observed", "zero",
                fifelse(get(reason_col) == "reference_has_no_self_comparison",
                        "na", "finite"))]
  dt[, fill := fifelse(state == "zero", STATE_GREY,
                fifelse(state == "na", STATE_GREY2, div_col(get(effect_col))))]
  dt[, star := ""]
  if (all(c(q_col, outside_col) %in% names(dt))) {
    dt[get(outside_col) %in% c("above", "below") & !is.na(get(q_col)) &
         get(q_col) < 0.01, star := "**"]
    dt[get(outside_col) %in% c("above", "below") & !is.na(get(q_col)) &
         get(q_col) >= 0.01 & get(q_col) < 0.05, star := "*"]
  }
  dt[]
}

# ---------------- theme ----------------
th4 <- theme_classic(base_size = 7, base_family = "sans") +
  theme(
    axis.line         = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks        = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks.length = unit(1.2, "pt"),
    axis.text         = element_text(size = 6, colour = "black"),
    axis.title        = element_text(size = 6.4, colour = "black"),
    strip.background  = element_blank(),
    strip.text        = element_text(size = 6, colour = "black", hjust = 0),
    plot.title.position = "plot",
    plot.title        = element_text(size = 8, face = "bold", hjust = 0,
                                     margin = margin(b = 2)),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 5.6),
    legend.key.size   = unit(7, "pt"),
    legend.margin     = margin(0, 0, 0, 0),
    plot.margin       = margin(2, 3, 2, 2, "pt"),
    panel.grid        = element_blank()
  )

# patchwork adds a 5.5 pt default margin around an assembled plot, which shifts
# the panel letter right of where a single ggplot puts it. Same fix as Figure 3.
letter_theme <- theme(plot.margin = margin(0, 0, 0, 0, "pt"),
  plot.title = element_text(family = "sans", size = 8, face = "bold", hjust = 0,
                            margin = margin(2, 0, 3, 2, "pt")))
flush_assembly <- function(p, letter) {
  p + plot_annotation(title = letter, theme = letter_theme)
}

# ---------------- output ----------------
save_panel <- function(p, name, w_mm, h_mm) {
  saveRDS(p, file.path(ODIR, paste0(name, ".rds")))
  ggsave(file.path(PDIR, paste0(name, ".png")), p, width = w_mm, height = h_mm,
         units = "mm", dpi = 400, bg = "white")
  ggsave(file.path(PDIR, paste0(name, ".pdf")), p, width = w_mm, height = h_mm,
         units = "mm", device = cairo_pdf, bg = "white")
  invisible(p)
}

# ---------------- input guards ----------------
need_cols <- function(dt, cols, what = deparse(substitute(dt))) {
  miss <- setdiff(cols, names(dt))
  if (length(miss)) stop(what, " is missing column(s): ", paste(miss, collapse = ", "))
  invisible(TRUE)
}
need_rows <- function(dt, n, what = deparse(substitute(dt))) {
  if (nrow(dt) != n) stop(what, " has ", nrow(dt), " rows, expected ", n)
  invisible(TRUE)
}
