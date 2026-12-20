# Figure S10: Five-reference gene-neighborhood robustness (S_REF4):
# (A) 1x5 metagene profiles, (B) TE vs non-TE SV zone distribution, (C) 8 TE x 5 zones local-shift matrix

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")

cat("=== Generating Figure S10 ===\n")

ref_order <- c("PlasH1", "PtriH1", "PnigH1", "Pdav", "PeupH1")

# --- Panel A: 1x5 faceted metagene profiles (TE coverage % + SV endpoint incidence/Mb) ---
mg <- read_tsv(file.path(REF_DIR, "S_REF4_metagene.tsv"), show_col_types = FALSE) %>%
  filter(query_panel == "common22", gene_scope == "all_numbered_genes",
         scope %in% c("all_SV", "TE_supported")) %>%
  mutate(reference = factor(reference, levels = ref_order))

mg_te <- mg %>%
  filter(scope == "all_SV") %>%
  distinct(reference, bin_id, TE_coverage_pct)

# Dual-axis scaling: map SV incidence (0..5500 /Mb) onto TE% (0..55 %) via factor 100
scale_fac <- 100

pA <- ggplot() +
  geom_area(data = mg_te, aes(x = bin_id, y = TE_coverage_pct), fill = "#D8E4EE", alpha = 0.75) +
  geom_line(data = mg_te, aes(x = bin_id, y = TE_coverage_pct), colour = "#5A78A8", linewidth = 0.42) +
  geom_line(data = mg, aes(x = bin_id, y = record_endpoint_incidence_per_Mb / scale_fac, colour = scope), linewidth = 0.50) +
  geom_vline(xintercept = c(50.5, 100.5), linetype = "dashed", colour = "#666666", linewidth = 0.30) +
  facet_wrap(~ reference, ncol = 5) +
  scale_colour_manual(
    values = c("all_SV" = "#1F2328", "TE_supported" = "#EF4359"),
    labels = c("all_SV" = "All SV endpoints", "TE_supported" = "TE-supported SV endpoints"),
    name = "SV track (right axis)"
  ) +
  scale_x_continuous(breaks = c(1, 50.5, 100.5, 150), labels = c("-5k", "TSS", "TES", "+5k"), expand = c(0.02, 0.02)) +
  scale_y_continuous(
    name = "TE coverage (% , shaded)",
    limits = c(0, 58), breaks = c(0, 20, 40),
    sec.axis = sec_axis(~ . * scale_fac, name = "SV endpoints / Mb", breaks = c(0, 2000, 4000))
  ) +
  labs(
    tag = "A", title = "Metagene TE coverage and SV endpoint incidence across five reference genomes (common 22 queries)",
    x = NULL
  ) +
  theme_pub(base_size = 6.6) +
  theme(
    legend.position = "top",
    panel.spacing = unit(3.8, "mm"),
    axis.text.x = element_text(size = FONT_L4_DENSE)
  )

# --- Panel B: TE-supported vs non-TE SV distribution across 5 zones (window_bp = 2000, NO null stars) ---
pos_ord <- c("exon", "intron", "promoter", "downstream", "distal")
pos_lab <- c("Exon", "Intron", "Promoter\n(2 kb)", "Downstream\n(2 kb)", "Distal\nintergenic")

pcomp <- read_tsv(file.path(REF_DIR, "S_REF4_position_composition.tsv"), show_col_types = FALSE) %>%
  filter(query_panel == "common22", window_bp == 2000,
         scope %in% c("TE_supported", "no_detected_TE_support")) %>%
  mutate(
    reference = factor(reference, levels = ref_order),
    pos_f = factor(pos_class, levels = pos_ord, labels = pos_lab),
    scope_lab = ifelse(scope == "TE_supported", "TE-supported SV", "No detected TE support"),
    scope_lab = factor(scope_lab, levels = c("TE-supported SV", "No detected TE support"))
  )

pB <- ggplot(pcomp, aes(x = pos_f, y = 100 * frac, fill = reference)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  facet_wrap(~ scope_lab, ncol = 1) +
  scale_fill_manual(values = PAL_REF[ref_order], name = "Reference") +
  scale_y_continuous(limits = c(0, 68), breaks = seq(0, 60, 20), expand = c(0, 0)) +
  labs(
    tag = "B", title = "SV zone distribution (2 kb windows; descriptive)",
    subtitle = "Each TE-status group normalized independently to 100%",
    x = NULL, y = "Share of SVs within group (%)"
  ) +
  theme_pub(base_size = 6.6) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(size = FONT_L4_DENSE),
    panel.spacing = unit(2.2, "mm")
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# --- Panel C: 8 TE groups x 5 zones local-shift 5-reference median log2(O/E) + agreement ---
peff <- read_tsv(file.path(REF_DIR, "S_REF4_position_effect.tsv"), show_col_types = FALSE) %>%
  filter(query_panel == "common22", method == "local_shift_1Mb", level == "group", q_family == "group40")

te8_ord <- c("Gypsy", "Copia", "Other LTR", "LINE", "SINE", "TIR", "Helitron", "Unclassified")

peff_sum <- peff %>%
  group_by(id, pos_class) %>%
  summarise(
    med_log2 = median(log2_ratio, na.rm = TRUE),
    n_pos = sum(log2_ratio > 0, na.rm = TRUE),
    n_neg = sum(log2_ratio < 0, na.rm = TRUE),
    n_sig = sum(!is.na(q) & q < 0.05, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    n_agree = pmax(n_pos, n_neg),
    lbl = sprintf("%+.2f\n(%d/5)", med_log2, n_agree),
    id_f = factor(id, levels = rev(te8_ord)),
    pos_f = factor(pos_class, levels = pos_ord, labels = pos_lab),
    log2_cap = pmax(-3.5, pmin(1.5, med_log2)),
    txt_col = ifelse(abs(med_log2) >= 2.2, "white", COL_INK)
  )

pC <- ggplot(peff_sum, aes(x = pos_f, y = id_f, fill = log2_cap)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = lbl, colour = txt_col), size = PT_L4, lineheight = 0.92) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = "#1F5FA0", mid = "#F7F7F7", high = "#D63031", midpoint = 0,
    limits = c(-3.5, 1.5), breaks = c(-3, -1.5, 0, 1.5),
    name = expression("5-ref median "*log[2]*"(O/E)")
  ) +
  labs(
    tag = "C", title = "8 TE classes x 5 zones local-shift enrichment (5-ref median)",
    subtitle = "Cell labels: 5-reference median log2(O/E) and sign agreement (x/5; local_shift_1Mb, group40)",
    x = NULL, y = NULL
  ) +
  theme_pub(base_size = 6.6) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = FONT_L3_STD),
    axis.text.y = element_text(size = FONT_L3_STD, face = "bold"),
    legend.position = "bottom"
  ) +
  guides(fill = guide_colorbar(barwidth = unit(48, "mm"), barheight = unit(2.6, "mm"), title.position = "top", title.hjust = 0.5))

bottom_s10 <- (wrap_elements(full = pB) | wrap_elements(full = pC)) + plot_layout(widths = c(0.95, 1.15))
fig_s10 <- pA / bottom_s10 + plot_layout(heights = c(0.82, 1.38))

save_supp_fig(fig_s10, "FigureS10", width_mm = 192, height_mm = 248)
