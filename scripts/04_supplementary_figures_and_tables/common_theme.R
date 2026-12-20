# Shared theme, Vivid-A palette, tree order, and export utilities
# All outputs go strictly under A:/Populus_TE/论文撰写_20261119/补充材料_交付包/

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
  library(patchwork)
  library(svglite)
  library(pdftools)
  library(magick)
})

# ==============================================================================
# Unified 4-Tier SCI Q1 Typography System (Identical across Fig 1-7 & Fig S1-S11)
# ==============================================================================
FONT_L1_TAG   <- 12.0  # Panel tags (A-G), Arial Bold
FONT_L2_TITLE <- 8.0   # Axis titles, Panel titles, Column/Legend titles
FONT_L3_STD   <- 7.0   # Standard axis ticks, Legend items, Facet strips, Callouts
FONT_L4_DENSE <- 6.0   # Dense micro-labels (26-27 assemblies, 65 models, cells, notes; floor = 6.0 pt)

# ggplot2 geom_text / annotate size is in mm (1 pt = 1/.pt mm)
PT_L2 <- FONT_L2_TITLE / ggplot2::.pt
PT_L3 <- FONT_L3_STD   / ggplot2::.pt
PT_L4 <- FONT_L4_DENSE / ggplot2::.pt

ROOT_A   <- "A:/Populus_TE"
ROOT_W   <- file.path(ROOT_A, "论文撰写_20261119")
DATA_DIR <- file.path(ROOT_W, "主图与绘图资料汇总", "02_绘图数据")
REF_DIR  <- file.path(ROOT_A, "09_Analysis_Results", "TE_SV_DS", "Codex_v007_Reference_Robustness", "plotting_package_supp_reference")
SVDS_DIR <- file.path(ROOT_A, "09_Analysis_Results", "SV_DS", "02_Source_Data")
PROM_DIR <- file.path(ROOT_A, "09_Analysis_Results", "TE_SV_DS", "Codex_v009_Fig5_Plas26", "data")
G_EXP    <- "G:/Pan_genome-meta-transcript/Pop_TE_EXP"

OUT_ROOT <- file.path(ROOT_W, "补充材料_交付包")
OUT_FIG  <- file.path(OUT_ROOT, "01_补充图_矢量与高清位图")
OUT_TAB  <- file.path(OUT_ROOT, "02_补充表_Excel与TSV")
OUT_TSV  <- file.path(OUT_TAB, "tsv_sources")
OUT_CAP  <- file.path(OUT_ROOT, "03_补充图注与表注")
OUT_SCR  <- file.path(OUT_ROOT, "04_绘图与制表脚本")
OUT_SUM_SUPP <- file.path(ROOT_W, "图片汇总", "补充图")

dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TSV, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_CAP, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_SCR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_SUM_SUPP, recursive = TRUE, showWarnings = FALSE)

# Load official Vivid-A palette
pal_df <- read_tsv(
  file.path(ROOT_W, "主图与绘图资料汇总", "03_绘图脚本", "统一配色", "TE_SV_palette.tsv"),
  show_col_types = FALSE
)
PAL_TE <- setNames(pal_df$hex[pal_df$variable == "TE"], pal_df$category_key[pal_df$variable == "TE"])
PAL_SV <- setNames(pal_df$hex[pal_df$variable == "SV"], pal_df$category_key[pal_df$variable == "SV"])

# Harmonized 5-section colors (distinct from Vivid-A TE/SV main hues)
PAL_SEC <- c(
  "Turanga"    = "#B55D3C",
  "Populus"    = "#3E8E7E",
  "Aigeiros"   = "#5A78A8",
  "Tacamahaca" = "#7B6AA6",
  "Leucoides"  = "#C28B2E",
  "Outgroup"   = "#8C8C8C"
)

# 5-reference colors (aligned with sections)
PAL_REF <- c(
  "PlasH1" = "#C28B2E",
  "PtriH1" = "#7B6AA6",
  "PnigH1" = "#5A78A8",
  "Pdav"   = "#3E8E7E",
  "PeupH1" = "#B55D3C",
  "PlasH1 (all 26)" = "#6B4E16"
)

# Neutral grays
COL_NULL   <- "#D9D9D9"
COL_NA     <- "#E6E6E6"
COL_NEUT   <- "#B9B9BD"
COL_INK    <- "#1F2328"

# Load canonical tree order and unit metadata
tip_meta <- read_tsv(file.path(DATA_DIR, "Figure1", "01_tip_metadata.tsv"), show_col_types = FALSE)
tree_ord <- read_tsv(file.path(DATA_DIR, "Figure1", "00_tree_display_order.tsv"), show_col_types = FALSE) %>%
  arrange(top_to_bottom)
INGROUP_UNITS <- tree_ord$unit_id[tree_ord$unit_id != "OUT_Spur"]

# Map unit_id -> unique short assembly_code (ensuring H1/H2 haplotypes are always distinct)
make_short_code <- function(uid, code) {
  case_when(
    grepl("_H1$", uid) ~ paste0(sub("H1$", "", code), "H1"),
    grepl("_H2$", uid) ~ paste0(sub("H2$", "", code), "H2"),
    uid == "OUT_Spur"  ~ "Spur",
    TRUE               ~ code
  )
}
tip_meta <- tip_meta %>% mutate(short_code = make_short_code(unit_id, assembly_code))
UNIT_TO_CODE <- setNames(tip_meta$short_code, tip_meta$unit_id)
UNIT_TO_SEC  <- setNames(tip_meta$section, tip_meta$unit_id)
UNIT_TO_SP   <- setNames(tip_meta$scientific_name, tip_meta$unit_id)

# Normalize Panagram / VCF sample names to unit_id
sample_to_unit <- function(x) {
  x <- as.character(x)
  map <- c(
    "Plas_hap1" = "HR9_Plas_H1", "PlasH1" = "HR9_Plas_H1",
    "Plas_hap2" = "HR9_Plas_H2", "PlasH2" = "HR9_Plas_H2",
    "Ptri_hap1" = "HR9_Ptri_H1", "PtriH1" = "HR9_Ptri_H1",
    "Ptri_hap2" = "HR9_Ptri_H2", "PtriH2" = "HR9_Ptri_H2",
    "Pnig_hap1" = "HR9_Pnig_H1", "PnigH1" = "HR9_Pnig_H1",
    "Pnig_hap2" = "HR9_Pnig_H2", "PnigH2" = "HR9_Pnig_H2",
    "Peup_hap1" = "HR9_Peup_H1", "PeupH1" = "HR9_Peup_H1",
    "Peup_hap2" = "HR9_Peup_H2", "PeupH2" = "HR9_Peup_H2"
  )
  out <- ifelse(x %in% names(map), unname(map[x]),
                ifelse(grepl("^(SP19_|HR9_|OUT_)", x), x, paste0("SP19_", x)))
  out
}

# Standard SCI Q1 publication theme (Arial, exact 4-tier fixed sizes: 12 / 8 / 7 / 6 pt)
theme_pub <- function(base_size = FONT_L2_TITLE, base_family = "sans") {
  theme_classic(base_size = FONT_L2_TITLE, base_family = base_family) %+replace%
    theme(
      text              = element_text(family = base_family, colour = COL_INK),
      plot.tag          = element_text(size = FONT_L1_TAG, face = "bold", colour = COL_INK),
      plot.title        = element_text(size = FONT_L2_TITLE, face = "bold", hjust = 0, margin = margin(b = 3)),
      plot.subtitle     = element_text(size = FONT_L4_DENSE, colour = "#555555", hjust = 0, margin = margin(b = 4)),
      plot.caption      = element_text(size = FONT_L4_DENSE, colour = "#555555", hjust = 0),
      axis.title        = element_text(size = FONT_L2_TITLE, colour = COL_INK),
      axis.text         = element_text(size = FONT_L3_STD, colour = "#2C3035"),
      axis.line         = element_line(colour = "#333333", linewidth = 0.35),
      axis.ticks        = element_line(colour = "#333333", linewidth = 0.30),
      axis.ticks.length = unit(2, "pt"),
      strip.background  = element_rect(fill = "#F3F4F6", colour = NA),
      strip.text        = element_text(size = FONT_L3_STD, face = "bold", colour = COL_INK, margin = margin(2, 3, 2, 3)),
      legend.title      = element_text(size = FONT_L2_TITLE, face = "bold"),
      legend.text       = element_text(size = FONT_L3_STD),
      legend.key.size   = unit(3.2, "mm"),
      legend.background = element_rect(fill = NA, colour = NA),
      legend.margin     = margin(1, 1, 1, 1),
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      plot.background   = element_rect(fill = "white", colour = NA),
      panel.background  = element_rect(fill = "white", colour = NA),
      plot.margin       = margin(4, 5, 4, 5)
    )
}

# Export PDF (Cairo), SVG (svglite), 300 dpi PNG (delivery pkg), AND PDF + 300 dpi LZW TIFF (图片汇总/补充图)
save_supp_fig <- function(plot_obj, fig_stem, width_mm = 210, height_mm = 250, dpi = 300) {
  # Enforce unified 210 mm A4 page width (matching Main Figures 1-7) so 12/8/7/6 pt typography has identical visual density
  if (width_mm < 210) {
    scale_f <- 210 / width_mm
    width_mm <- 210
    height_mm <- min(282, round(height_mm * (0.5 + 0.5 * scale_f)))
  }
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4
  pdf_path     <- file.path(OUT_FIG, paste0(fig_stem, ".pdf"))
  svg_path     <- file.path(OUT_FIG, paste0(fig_stem, ".svg"))
  png_path     <- file.path(OUT_FIG, paste0(fig_stem, ".png"))
  sum_pdf_path <- file.path(OUT_SUM_SUPP, paste0(fig_stem, ".pdf"))
  sum_tif_path <- file.path(OUT_SUM_SUPP, paste0(fig_stem, ".tif"))

  # PDF via cairo_pdf (embeds Arial cleanly on Windows)
  cairo_pdf(pdf_path, width = w_in, height = h_in, family = "Arial", bg = "white")
  print(plot_obj)
  dev.off()

  # Copy exact Cairo PDF to 图片汇总/补充图
  file.copy(pdf_path, sum_pdf_path, overwrite = TRUE)

  # Render 300 dpi LZW-compressed 24-bit RGB TIFF from the exact Cairo PDF
  bm300 <- pdftools::pdf_render_page(sum_pdf_path, page = 1, dpi = dpi)
  img <- magick::image_read(bm300)
  img <- magick::image_background(img, "white", flatten = TRUE)
  img <- magick::image_convert(img, type = "TrueColor", colorspace = "sRGB", matte = FALSE)
  magick::image_write(img, path = sum_tif_path, format = "tiff", compression = "LZW", density = sprintf("%dx%d", dpi, dpi))

  # SVG via svglite
  svglite::svglite(svg_path, width = w_in, height = h_in, system_fonts = list(sans = "Arial"), bg = "white")
  print(plot_obj)
  dev.off()

  # PNG 300 dpi via cairo (for delivery package + quick preview)
  png(png_path, width = w_in, height = h_in, units = "in", res = dpi, type = "cairo", family = "Arial", bg = "white")
  print(plot_obj)
  dev.off()

  cat(sprintf("[OK] Saved %s (%.0f x %.0f mm): PDF=%d B, LZW-TIF=%d B\n",
              fig_stem, width_mm, height_mm,
              file.info(sum_pdf_path)$size, file.info(sum_tif_path)$size))
}
