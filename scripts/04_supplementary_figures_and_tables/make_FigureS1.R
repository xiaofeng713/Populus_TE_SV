# Figure S1: Per-assembly 1-Mb TE-gene scatter (A), own-region TE coverage heatmap (B),
# and section-stratified TE sequence divergence spectra (C)

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")

cat("=== Generating Figure S1 ===\n")

# --- Panel A: 27-assembly faceted 1-Mb window TE vs gene body scatter ---
win_df <- read_tsv(file.path(DATA_DIR, "Figure1/22_all_window_scatter.tsv"), show_col_types = FALSE)
cor_df <- read_tsv(file.path(DATA_DIR, "Figure1/22_within_assembly_correlations.tsv"), show_col_types = FALSE)

ing_meta <- tip_meta %>%
  filter(analysis_role == "INGROUP") %>%
  mutate(unit_id = factor(unit_id, levels = INGROUP_UNITS)) %>%
  arrange(unit_id) %>%
  mutate(facet_lab = paste0(short_code, " (", substr(section, 1, 3), ")"))

facet_levels <- ing_meta$facet_lab

win_plot <- win_df %>%
  left_join(ing_meta %>% select(unit_id, assembly_code, section, facet_lab), by = "unit_id") %>%
  mutate(facet_lab = factor(facet_lab, levels = facet_levels))

cor_lab <- cor_df %>%
  left_join(ing_meta %>% select(unit_id, section, facet_lab), by = "unit_id") %>%
  mutate(
    facet_lab = factor(facet_lab, levels = facet_levels),
    lbl = sprintf("\u03c1 = %.3f\nn = %d", rho, n_windows)
  )

pA <- ggplot(win_plot, aes(x = gene_pct, y = TE_pct)) +
  geom_point(aes(colour = section), alpha = 0.24, size = 0.42, stroke = 0, show.legend = FALSE) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#1F2328", linewidth = 0.45) +
  geom_text(
    data = cor_lab, aes(x = 76, y = 96, label = lbl),
    hjust = 1, vjust = 1, size = PT_L4, lineheight = 0.92, colour = COL_INK, fontface = "bold"
  ) +
  facet_wrap(~ facet_lab, ncol = 7) +
  scale_colour_manual(values = PAL_SEC) +
  scale_x_continuous(limits = c(0, 80), breaks = c(0, 40, 80), expand = c(0.02, 0.02)) +
  scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = c(0.02, 0.02)) +
  labs(
    tag = "A", title = "Within-assembly TE vs. gene-body coverage across 11,131 qualifying 1-Mb windows (27 Populus assemblies)",
    x = "Gene-body coverage (%)",
    y = "TE coverage (%)"
  ) +
  theme_pub(base_size = 6.8) +
  theme(
    strip.text = element_text(size = FONT_L4_DENSE, margin = margin(1.5, 2, 1.5, 2)),
    panel.spacing = unit(1.6, "mm"),
    axis.text = element_text(size = FONT_L4_DENSE),
    plot.title = element_text(size = FONT_L2_TITLE)
  )

# --- Panel B: Own-region TE coverage (%) heatmap across 27 assemblies x 4 regions ---
reg_df <- read_tsv(file.path(DATA_DIR, "Figure1/15_gene_regions.tsv"), show_col_types = FALSE) %>%
  filter(unit_id %in% INGROUP_UNITS) %>%
  mutate(
    region_clean = recode(region,
      "Intergenic" = "Intergenic",
      "Promoter (2 kb)" = "Promoter\n(2 kb)",
      "Intron / gene body" = "Intron",
      "Exon" = "Exon"
    ),
    region_clean = factor(region_clean, levels = c("Intergenic", "Promoter\n(2 kb)", "Intron", "Exon")),
    unit_id = factor(unit_id, levels = rev(INGROUP_UNITS)),
    code = factor(unname(UNIT_TO_CODE[as.character(unit_id)]),
                  levels = rev(unname(UNIT_TO_CODE[INGROUP_UNITS]))),
    txt_col = ifelse(TE_pct >= 42, "white", COL_INK)
  )

pB <- ggplot(reg_df, aes(x = region_clean, y = code, fill = TE_pct)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1f", TE_pct), colour = txt_col), size = PT_L4) +
  scale_colour_identity() +
  scale_fill_gradientn(
    colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#084594"),
    limits = c(0, 75), breaks = c(0, 25, 50, 75),
    name = "Region own\nTE cov. (%)"
  ) +
  labs(
    tag = "B", title = "Own-region TE coverage (% of each zone)",
    x = NULL, y = NULL
  ) +
  theme_pub(base_size = 6.8) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y = element_text(size = FONT_L4_DENSE),
    axis.text.x = element_text(size = FONT_L3_STD),
    legend.position = "bottom",
    legend.key.width = unit(16, "mm"),
    legend.key.height = unit(2.5, "mm"),
    plot.title = element_text(size = FONT_L2_TITLE)
  )

# --- Panel C: Section-stratified TE sequence divergence spectra (5 sections, species-balanced within section) ---
div_df <- read_tsv(file.path(DATA_DIR, "Figure1/17_divergence.tsv"), show_col_types = FALSE) %>%
  filter(unit_id %in% INGROUP_UNITS, divergence_bin >= 0, divergence_bin <= 40) %>%
  left_join(tip_meta %>% select(unit_id, species_group, section), by = "unit_id")

te_stack_order <- c("Gypsy", "Copia", "Other LTR", "LINE", "SINE", "TIR", "Helitron", "Unclassified")
div_sec <- div_df %>%
  filter(category %in% te_stack_order) %>%
  group_by(section, species_group, category, divergence_bin) %>%
  summarise(sp_pct = mean(genome_pct, na.rm = TRUE), .groups = "drop") %>%
  group_by(section, category, divergence_bin) %>%
  summarise(mean_pct = mean(sp_pct, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    section = factor(section, levels = c("Turanga", "Populus", "Aigeiros", "Tacamahaca", "Leucoides")),
    category = factor(category, levels = rev(te_stack_order))
  )

pC <- ggplot(div_sec, aes(x = divergence_bin, y = mean_pct, fill = category)) +
  geom_area(position = "stack", alpha = 0.92, colour = NA) +
  facet_wrap(~ section, ncol = 1, scales = "fixed") +
  scale_fill_manual(values = PAL_TE[te_stack_order], breaks = te_stack_order, name = "TE class") +
  scale_x_continuous(limits = c(0, 40), breaks = seq(0, 40, 10), expand = c(0.01, 0.01)) +
  scale_y_continuous(expand = c(0.02, 0.04)) +
  labs(
    tag = "C", title = "Section-stratified TE divergence spectra",
    x = "Sequence divergence from pan-TE consensus (%)",
    y = "Genome coverage per 1% bin (%)"
  ) +
  theme_pub(base_size = 6.8) +
  theme(
    strip.text = element_text(size = FONT_L3_STD, face = "bold.italic"),
    panel.spacing = unit(1.8, "mm"),
    legend.position = "bottom",
    legend.key.size = unit(2.8, "mm"),
    legend.text = element_text(size = FONT_L4_DENSE),
    plot.title = element_text(size = FONT_L2_TITLE)
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

fig_s1 <- pA / (pB | pC) + plot_layout(heights = c(1.12, 1.0), widths = c(1, 1))
# Fix bottom widths cleanly:
bottom_row <- (pB | pC) + plot_layout(widths = c(0.95, 1.15))
fig_s1 <- pA / bottom_row + plot_layout(heights = c(1.18, 1.05))

save_supp_fig(fig_s1, "FigureS1", width_mm = 190, height_mm = 258)
