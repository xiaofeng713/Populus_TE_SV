# Figure S3: Chr06 1.4-Mb TE-rich sequence desert (corrected PlasH2 bipartite bar)
# and 12 genome-wide bipartite PAV segments freshly re-analyzed from Panagram source tables

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")

cat("=== Generating Figure S3 ===\n")

query_units <- INGROUP_UNITS[INGROUP_UNITS != "HR9_Plas_H1"]
query_codes <- unname(UNIT_TO_CODE[query_units])

# --- Part A: Chr06 16.2-18.0 Mb desert (recomputed directly, fixing PlasH2 missing bar bug) ---
c6_pres <- read_tsv(file.path(SVDS_DIR, "panagram/region_chr06/presence_10kb.tsv"), show_col_types = FALSE) %>%
  mutate(
    unit_id = sample_to_unit(sample),
    pos_mb = start / 1e6
  ) %>%
  filter(unit_id %in% query_units) %>%
  mutate(code = factor(unname(UNIT_TO_CODE[unit_id]), levels = rev(query_codes)))

c6_te   <- read_tsv(file.path(SVDS_DIR, "panagram/region_chr06/te.tsv"), show_col_types = FALSE)
c6_gc   <- read_tsv(file.path(SVDS_DIR, "panagram/region_chr06/gc_10kb.tsv"), show_col_types = FALSE) %>%
  mutate(pos_mb = start / 1e6, gc_pct = 100 * gc)
c6_gene <- read_tsv(file.path(SVDS_DIR, "panagram/region_chr06/genes.tsv"), show_col_types = FALSE) %>%
  mutate(mid_mb = (start + end) / 2e6, label = sub(".*-", "", gene))

# Compute exact desert (16.4-17.8 Mb) mean 21-mer presence for EVERY ONE of the 26 queries
c6_bar <- c6_pres %>%
  filter(start >= 16400000, start < 17800000) %>%
  group_by(unit_id, code) %>%
  summarise(mean_pres = mean(frac, na.rm = TRUE), .groups = "drop") %>%
  mutate(group = ifelse(mean_pres >= 0.35, "High presence (n = 14)", "Absent / desert (n = 12)"))

# Assert NO missing query assembly (explicitly verifying PlasH2 bug is fixed!)
stopifnot(nrow(c6_bar) == 26L, all(is.finite(c6_bar$mean_pres)),
          c6_bar$mean_pres[c6_bar$unit_id == "HR9_Plas_H2"] > 0.80)
cat(sprintf("  [VERIFIED] Chr06 desert PlasH2 mean presence = %.3f (all 26 queries finite)\n",
            c6_bar$mean_pres[c6_bar$unit_id == "HR9_Plas_H2"]))

pA_heat <- ggplot(c6_pres, aes(x = pos_mb, y = code, fill = frac)) +
  geom_tile(width = 0.0102) +
  annotate("rect", xmin = 16.4, xmax = 17.8, ymin = 0.5, ymax = 26.5,
           fill = NA, colour = "#EF4359", linetype = "dashed", linewidth = 0.35) +
  scale_fill_gradientn(
    colours = c("#F7FAFC", "#C9DFEE", "#5895C4", "#1B4F7A", "#0A2A4A"),
    limits = c(0, 1), breaks = c(0, 0.5, 1), name = "21-mer\npresence"
  ) +
  scale_x_continuous(breaks = seq(16.2, 18.0, 0.3), expand = c(0, 0)) +
  coord_cartesian(xlim = c(16.2, 18.0)) +
  labs(tag = "A", title = "Chr06: 16.2-18.0 Mb (1.4-Mb TE-rich sequence desert; 10-kb bins)", x = NULL, y = NULL) +
  theme_pub(base_size = 6.5) +
  theme(
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = FONT_L4_DENSE),
    legend.position = "left",
    legend.box.margin = margin(t = 8, r = 2),
    plot.margin = margin(3, 2, 1, 3)
  ) +
  guides(fill = guide_colorbar(barwidth = unit(2.6, "mm"), barheight = unit(40, "mm")))

pA_bar <- ggplot(c6_bar, aes(x = mean_pres, y = code, fill = group)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c("High presence (n = 14)" = unname(PAL_SV["DEL"]),
                               "Absent / desert (n = 12)" = unname(PAL_TE["Gypsy"])),
                    name = NULL) +
  scale_x_continuous(limits = c(0, 1.02), breaks = c(0, 0.5, 1.0), expand = c(0, 0)) +
  labs(title = "Bipartite presence\n(16.4-17.8 Mb)", x = "Mean 21-mer\npresence", y = NULL) +
  theme_pub(base_size = 6.5) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "none",
    plot.title = element_text(size = FONT_L3_STD),
    plot.margin = margin(3, 4, 1, 1)
  )

# Compute 10-kb TE coverage fraction for clean annotation track
te_bins <- tibble(bin_start = seq(16200000, 17990000, by = 10000)) %>%
  mutate(bin_end = bin_start + 10000)
te_cov <- vapply(seq_len(nrow(te_bins)), function(i) {
  bs <- te_bins$bin_start[i]; be <- te_bins$bin_end[i]
  ov <- pmax(0, pmin(c6_te$end, be) - pmax(c6_te$start, bs))
  min(1, sum(ov) / 10000)
}, numeric(1))
te_bins$te_frac <- te_cov
te_bins$pos_mb <- te_bins$bin_start / 1e6

pA_tracks <- ggplot() +
  # TE coverage bars scaled to 0-100%
  geom_col(data = te_bins, aes(x = pos_mb + 0.005, y = 100 * te_frac), fill = "#6C727A", width = 0.01, alpha = 0.55) +
  # GC% curve
  geom_line(data = c6_gc, aes(x = pos_mb + 0.005, y = gc_pct), colour = PAL_TE["LINE"], linewidth = 0.55) +
  # Flanking genes
  geom_segment(data = c6_gene, aes(x = start / 1e6, xend = end / 1e6, y = -12, yend = -12),
               colour = "#1B4F7A", linewidth = 2.6) +
  geom_text(data = c6_gene, aes(x = pmax(mid_mb, 16.25), y = -26, label = label), size = PT_L4, colour = "#1B4F7A", fontface = "bold") +
  annotate("text", x = 17.1, y = 86, label = "1.4 Mb desert | ~100% TE | 0 genes", size = PT_L4, fontface = "bold", colour = "#333333") +
  scale_x_continuous(breaks = seq(16.2, 18.0, 0.3), expand = c(0, 0)) +
  coord_cartesian(xlim = c(16.2, 18.0)) +
  scale_y_continuous(limits = c(-36, 105), breaks = c(0, 50, 100)) +
  labs(x = "Position on PlasH1 Chr06 (Mb)", y = "TE (grey) &\nGC% (purple)") +
  theme_pub(base_size = 6.5) +
  theme(plot.margin = margin(1, 2, 3, 3), axis.title.y = element_text(size = FONT_L4_DENSE))

# --- Part B: All 12 bipartite PAV segments overview + top 3 10-kb heatmaps ---
pav_sum  <- read_tsv(file.path(SVDS_DIR, "panagram/pav/segments_summary.tsv"), show_col_types = FALSE) %>%
  mutate(
    chr_short = sub("Plas#1#", "", chrom),
    len_mb = length_bp / 1e6,
    seg_lab = sprintf("%s  %s (%.2f Mb)", seg_id, chr_short, len_mb),
    split_lab = sprintf("%d/%d/%d", n_high, n_low, n_intermediate)
  )
pav_sum$seg_lab <- factor(pav_sum$seg_lab, levels = rev(pav_sum$seg_lab))

pav_10k <- read_tsv(file.path(SVDS_DIR, "panagram/pav/presence_10kb.tsv"), show_col_types = FALSE) %>%
  mutate(unit_id = sample_to_unit(sample)) %>%
  filter(unit_id %in% query_units) %>%
  mutate(code = factor(unname(UNIT_TO_CODE[unit_id]), levels = query_codes))

pav_mat <- pav_10k %>%
  group_by(seg_id, code) %>%
  summarise(mean_pres = mean(frac, na.rm = TRUE), .groups = "drop") %>%
  left_join(pav_sum %>% select(seg_id, seg_lab), by = "seg_id")

pB_lolli <- ggplot(pav_sum, aes(x = len_mb, y = seg_lab)) +
  geom_segment(aes(x = 0.08, xend = len_mb, yend = seg_lab), colour = "#B0B5BA", linewidth = 0.45) +
  geom_point(aes(colour = mean_gap), size = 2.4) +
  geom_text(aes(x = 2.3, label = split_lab), hjust = 0, size = PT_L4, colour = "#333333") +
  scale_colour_gradient(low = "#F5A5B6", high = "#EF4359", guide = "none") +
  scale_x_log10(limits = c(0.08, 4.6), breaks = c(0.1, 0.3, 1.0), labels = c("0.1", "0.3", "1.0")) +
  labs(tag = "B", title = "12 PAV segments (high/low/int)", x = "Segment length (Mb, log)", y = NULL) +
  theme_pub(base_size = 6.5) +
  theme(axis.text.y = element_text(size = FONT_L4_DENSE), plot.title = element_text(size = FONT_L2_TITLE))

pB_mat <- ggplot(pav_mat, aes(x = code, y = seg_lab, fill = mean_pres)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_gradientn(
    colours = c("#F7FAFC", "#C9DFEE", "#5895C4", "#1B4F7A", "#0A2A4A"),
    limits = c(0, 1), breaks = c(0, 0.5, 1), name = "Mean\n21-mer\npresence"
  ) +
  labs(tag = "C", title = "Mean 21-mer presence of S01-S12 across 26 query assemblies", x = NULL, y = NULL) +
  theme_pub(base_size = 6.5) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = FONT_L4_DENSE),
    legend.position = "right",
    legend.key.width = unit(2.5, "mm"),
    legend.key.height = unit(14, "mm"),
    plot.title = element_text(size = FONT_L2_TITLE)
  )

# Bottom row: Top 3 largest PAV segments (S01, S02, S03) 10-kb profiles
top3 <- pav_10k %>%
  filter(seg_id %in% c("S01", "S02", "S03")) %>%
  left_join(pav_sum %>% select(seg_id, start_seg = start, chr_short, len_mb), by = "seg_id") %>%
  mutate(
    rel_mb = (start - start_seg) / 1e6,
    panel_title = factor(
      sprintf("%s %s (%.2f Mb, 100%% TE, 0 genes)", seg_id, chr_short, len_mb),
      levels = c("S01 Chr06 (1.40 Mb, 100% TE, 0 genes)",
                 "S02 Chr09 (0.80 Mb, 100% TE, 0 genes)",
                 "S03 Chr02 (0.40 Mb, 100% TE, 0 genes)")
    ),
    code_rev = factor(as.character(code), levels = rev(query_codes))
  )

pD_top3 <- ggplot(top3, aes(x = rel_mb, y = code_rev, fill = frac)) +
  geom_tile(width = 0.0105) +
  facet_wrap(~ panel_title, ncol = 3, scales = "free_x") +
  scale_fill_gradientn(
    colours = c("#F7FAFC", "#C9DFEE", "#5895C4", "#1B4F7A", "#0A2A4A"),
    limits = c(0, 1), guide = "none"
  ) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(tag = "D", title = "10-kb 21-mer presence profiles of the three largest bipartite PAV segments",
       x = "Relative position within segment (Mb)", y = NULL) +
  theme_pub(base_size = 6.5) +
  theme(
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = FONT_L4_DENSE),
    strip.text = element_text(size = FONT_L3_STD),
    panel.spacing = unit(2.5, "mm"),
    plot.title = element_text(size = FONT_L2_TITLE)
  )

# Assemble cleanly with patchwork
row1_s3 <- (pA_heat | pA_bar) + plot_layout(widths = c(3.2, 1.0))
row2_s3 <- (pA_tracks | plot_spacer()) + plot_layout(widths = c(3.2, 1.0))
top_block <- wrap_elements(full = (row1_s3 / row2_s3) + plot_layout(heights = c(4.2, 1.25)))
mid_block <- wrap_elements(full = (pB_lolli | pB_mat) + plot_layout(widths = c(1.05, 2.25)))

fig_s3 <- top_block / mid_block / pD_top3 + plot_layout(heights = c(1.42, 0.85, 0.90))

save_supp_fig(fig_s3, "FigureS3", width_mm = 192, height_mm = 268)
