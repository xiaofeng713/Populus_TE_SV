# Figure S2: Representative cross-scale chromosomal inversions (genotypes, catalog scale,
# and 21-mer presence retention across inverted vs genome-wide windows)

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")
suppressPackageStartupMessages(library(ggrepel))

cat("=== Generating Figure S2 ===\n")

# --- Panel A: Schematic + 26-assembly genotype strips for flagship Chr04 inversions ---
gts <- read_tsv(file.path(SVDS_DIR, "fig2_26/E_case_gts.tsv"), show_col_types = FALSE) %>%
  mutate(
    unit_id = sample_to_unit(sample),
    code = factor(unname(UNIT_TO_CODE[unit_id]), levels = unname(UNIT_TO_CODE[INGROUP_UNITS[INGROUP_UNITS != "HR9_Plas_H1"]])),
    case_label = case_when(
      case_id == "Chr04_149905" ~ "Chr04: 15.94-16.09 Mb\n(149.9 kb, k = 19/26)",
      case_id == "Chr04_104934" ~ "Chr04: 25.01-25.12 Mb\n(104.9 kb, k = 26/26)",
      TRUE ~ case_id
    ),
    gt_status = case_when(
      state == "ref" ~ "0|0 Reference",
      state == "hom" ~ "1|1 Inverted (ALT)",
      state == "het" ~ "0|1 Heterozygous",
      TRUE ~ "Undetermined"
    ),
    gt_status = factor(gt_status, levels = c("0|0 Reference", "1|1 Inverted (ALT)", "Undetermined"))
  )

# Inversion topology schematic (top subpanel)
pA_schem <- ggplot() +
  # Reference forward bar
  geom_segment(aes(x = 0, xend = 100, y = 2.0, yend = 2.0), colour = "#A0A4A8", linewidth = 3.2, lineend = "butt") +
  geom_segment(aes(x = 96, xend = 100, y = 2.0, yend = 2.0), colour = "#A0A4A8", linewidth = 1.6,
               arrow = arrow(length = unit(2.6, "mm"), type = "closed")) +
  geom_segment(aes(x = 34, xend = 74, y = 2.0, yend = 2.0), colour = "#5D6670", linewidth = 3.2,
               arrow = arrow(length = unit(2.6, "mm"), type = "closed")) +
  # Inverted bar
  geom_segment(aes(x = 0, xend = 34, y = 1.0, yend = 1.0), colour = "#A0A4A8", linewidth = 3.2, lineend = "butt") +
  geom_segment(aes(x = 74, xend = 100, y = 1.0, yend = 1.0), colour = "#A0A4A8", linewidth = 3.2, lineend = "butt") +
  geom_segment(aes(x = 96, xend = 100, y = 1.0, yend = 1.0), colour = "#A0A4A8", linewidth = 1.6,
               arrow = arrow(length = unit(2.6, "mm"), type = "closed")) +
  geom_segment(aes(x = 74, xend = 34, y = 1.0, yend = 1.0), colour = PAL_SV["INV"], linewidth = 3.2,
               arrow = arrow(length = unit(2.8, "mm"), type = "closed")) +
  # Breakpoints
  geom_vline(xintercept = c(34, 74), linetype = "dashed", colour = "#666666", linewidth = 0.35) +
  annotate("text", x = -2, y = 2.0, label = "PlasH1 Reference", hjust = 1, size = PT_L3, fontface = "bold", colour = COL_INK) +
  annotate("text", x = -2, y = 1.0, label = "Inverted (ALT)", hjust = 1, size = PT_L3, fontface = "bold", colour = PAL_SV["INV"]) +
  annotate("text", x = 54, y = 2.42, label = "Homologous segment (21-mers preserved; orientation reversed)", size = PT_L3, colour = "#444444") +
  annotate("text", x = 34, y = 0.52, label = "Left breakpoint", size = PT_L4, colour = "#555555") +
  annotate("text", x = 74, y = 0.52, label = "Right breakpoint", size = PT_L4, colour = "#555555") +
  coord_cartesian(xlim = c(-22, 104), ylim = c(0.3, 2.7), clip = "off") +
  labs(tag = "A", title = "Chromosomal inversion topology and 26-assembly carrier genotypes for flagship Chr04 loci") +
  theme_void(base_size = 7.2) +
  theme(plot.tag = element_text(size = FONT_L1_TAG, face = "bold", colour = COL_INK), plot.title = element_text(size = FONT_L2_TITLE, face = "bold", hjust = 0, margin = margin(b = 2)))

pA_gt <- ggplot(gts, aes(x = code, y = case_label, fill = gt_status)) +
  geom_tile(colour = "#2C3035", linewidth = 0.25, width = 0.82, height = 0.68) +
  scale_fill_manual(
    values = c("0|0 Reference" = "#FFFFFF", "1|1 Inverted (ALT)" = unname(PAL_SV["INV"]), "Undetermined" = "#D9D9D9"),
    name = "Assembly genotype"
  ) +
  labs(
    x = "26 query assemblies (ordered by Figure 1A species tree)",
    y = NULL,
    caption = "Assemblies are the unit of analysis; 1|1 denotes the inverted ALT allele in a haploid/assembly query."
  ) +
  theme_pub(base_size = 7.0) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = FONT_L4_DENSE),
    axis.text.y = element_text(size = FONT_L3_STD, face = "bold"),
    legend.position = "bottom",
    legend.key = element_rect(colour = "#2C3035", linewidth = 0.3),
    plot.caption = element_text(size = FONT_L4_DENSE, colour = "#666666", hjust = 0)
  )

# --- Panel B: All 1,041 inversions span vs carrier count with 4 flagship loci highlighted ---
inv <- read_tsv(file.path(DATA_DIR, "Figure2/fig2_26/D_inversions.tsv"), show_col_types = FALSE) %>%
  mutate(
    size_kb = size_bp / 1000,
    flag = case_when(
      chrom == "PlasH1.Chr04" & abs(pos - 25013000) < 50000 & size_bp > 100000 ~ "Chr04: 25.01-25.12 Mb\n(104.9 kb, k = 26)",
      chrom == "PlasH1.Chr04" & abs(pos - 15941050) < 10000 & size_bp > 140000 ~ "Chr04: 15.94-16.09 Mb\n(149.9 kb, k = 19)",
      chrom == "PlasH1.Chr18" & size_bp > 650000 & size_bp < 710000 & n_carriers == 10 ~ "Chr18: 2.38-3.06 Mb\n(681.8 kb, k = 10)",
      chrom == "PlasH1.Chr07" & size_bp > 5500000 ~ "Chr07: 7.61-13.23 Mb\n(5.62 Mb, k = 1)",
      TRUE ~ NA_character_
    )
  )

pB <- ggplot(inv, aes(x = size_kb, y = n_carriers)) +
  geom_point(data = filter(inv, is.na(flag)), colour = PAL_SV["INV"], alpha = 0.35, size = 1.0) +
  geom_point(data = filter(inv, !is.na(flag)), colour = "#EF4359", fill = "#EF4359", shape = 23, size = 2.6, stroke = 0.5) +
  geom_label_repel(
    data = filter(inv, !is.na(flag)),
    aes(label = flag),
    size = PT_L4, fontface = "bold", colour = COL_INK, fill = "#FFF8F8",
    box.padding = 0.4, point.padding = 0.3, min.segment.length = 0,
    segment.colour = "#EF4359", segment.size = 0.35, seed = 42
  ) +
  scale_x_log10(
    breaks = c(0.1, 1, 10, 100, 1000, 5000),
    labels = c("0.1 kb", "1 kb", "10 kb", "100 kb", "1 Mb", "5 Mb")
  ) +
  scale_y_continuous(breaks = c(1, 5, 10, 15, 20, 26), limits = c(0, 27.5)) +
  labs(
    tag = "B", title = "Scale and sharing spectrum of all 1,041 PlasH1 inversions",
    x = "Inversion span (log scale)",
    y = "ALT-carrying assemblies (k / 26)"
  ) +
  theme_pub(base_size = 7.0) +
  theme(plot.title = element_text(size = FONT_L2_TITLE))

# --- Panel C: Alignment-free 21-mer presence retention across the 4 flagship inversion windows ---
pres1m <- read_tsv(file.path(DATA_DIR, "Figure2/panagram/presence_1mb.tsv"), show_col_types = FALSE) %>%
  mutate(
    unit_id = sample_to_unit(sample),
    section = unname(UNIT_TO_SEC[unit_id]),
    win_start = win * 1e6,
    win_end = (win + 1) * 1e6
  ) %>%
  filter(unit_id != "HR9_Plas_H1")

gw_med <- pres1m %>%
  group_by(unit_id, section) %>%
  summarise(locus = "Genome-wide\n(448 windows)", mean_pres = median(frac_present, na.rm = TRUE), .groups = "drop")

inv4_def <- tibble(
  locus = c("Chr04 104.9 kb\n(k = 26)", "Chr04 149.9 kb\n(k = 19)", "Chr18 681.8 kb\n(k = 10)", "Chr07 5.62 Mb\n(k = 1)"),
  chrom = c("Plas#1#Chr04", "Plas#1#Chr04", "Plas#1#Chr18", "Plas#1#Chr07"),
  w_min = c(25, 15, 2, 7),
  w_max = c(25, 16, 3, 13)
)

inv4_pres <- lapply(seq_len(nrow(inv4_def)), function(i) {
  pres1m %>%
    filter(chrom == inv4_def$chrom[i], win >= inv4_def$w_min[i], win <= inv4_def$w_max[i]) %>%
    group_by(unit_id, section) %>%
    summarise(mean_pres = mean(frac_present, na.rm = TRUE), .groups = "drop") %>%
    mutate(locus = inv4_def$locus[i])
}) %>% bind_rows()

c_df <- bind_rows(gw_med, inv4_pres) %>%
  mutate(
    locus = factor(locus, levels = c("Genome-wide\n(448 windows)", inv4_def$locus)),
    section = factor(section, levels = c("Leucoides", "Tacamahaca", "Aigeiros", "Populus", "Turanga"))
  )

pC <- ggplot(c_df, aes(x = locus, y = 100 * mean_pres)) +
  geom_boxplot(width = 0.52, outlier.shape = NA, fill = "#F2F4F8", colour = "#4A5568", linewidth = 0.35) +
  geom_jitter(aes(colour = section), width = 0.16, size = 1.35, alpha = 0.85) +
  scale_colour_manual(values = PAL_SEC, name = "Section") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(
    tag = "C", title = "21-mer retention across inverted windows",
    x = NULL,
    y = "Mean 21-mer presence (%)"
  ) +
  theme_pub(base_size = 7.0) +
  theme(
    axis.text.x = element_text(size = FONT_L4_DENSE),
    legend.position = "bottom",
    legend.key.size = unit(2.6, "mm"),
    plot.title = element_text(size = FONT_L2_TITLE)
  ) +
  guides(colour = guide_legend(nrow = 1))

top_s2 <- wrap_elements(full = (pA_schem / pA_gt) + plot_layout(heights = c(0.45, 0.58)))
bot_s2 <- wrap_elements(full = (pB | pC) + plot_layout(widths = c(1.02, 1.08)))
fig_s2 <- top_s2 / bot_s2 + plot_layout(heights = c(0.95, 1.15))

save_supp_fig(fig_s2, "FigureS2", width_mm = 190, height_mm = 215)
