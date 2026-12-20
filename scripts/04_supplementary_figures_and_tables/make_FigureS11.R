# Figure S11: Developing xylem 66 ASE candidates overview (A), pg8609 absolute H1 vs H2 TPM
# across 9 conditions / 27 libraries (B), and 6 diagnostic coding SNPs per-site Q30 verification (C)

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")

cat("=== Generating Figure S11 ===\n")

# --- Panel A: 66 candidate pairs ranked by consistent bias count & min_est_total ---
s9b <- read_tsv(file.path(OUT_TSV, "Table_S9B.tsv"), show_col_types = FALSE) %>%
  mutate(
    n_bias = pmax(n_H1_Biased, n_H2_Biased),
    is_pg8609 = (PG_ID == 8609),
    dir_lbl = factor(Candidate_Direction, levels = c("H2-biased", "H1-biased"))
  )

pA <- ggplot(s9b, aes(x = Min_Est_Total_Fragments, y = n_bias, colour = dir_lbl, size = Abs_TE_Diff_bp)) +
  geom_jitter(data = filter(s9b, !is_pg8609), height = 0.16, width = 0, alpha = 0.72) +
  geom_point(data = filter(s9b, is_pg8609), shape = 23, fill = "#EF4359", colour = "#1F2328", size = 3.8, stroke = 0.8) +
  annotate("label", x = 3424, y = 7.75, label = "pg8609 (Potri.002G162400)\n9/9 cond., rank #1 expr., |dTE| = 322 bp",
           hjust = 0.65, vjust = 1, size = PT_L4, fontface = "bold", colour = "#B2182B",
           fill = "#FFF8F8EE", label.size = 0.25, lineheight = 0.98) +
  annotate("segment", x = 3424, xend = 3424, y = 7.80, yend = 8.78, colour = "#B2182B", linewidth = 0.45) +
  scale_colour_manual(values = c("H2-biased" = "#EF4359", "H1-biased" = "#219FE2"), name = "Bias direction") +
  scale_size_continuous(range = c(1.2, 3.8), breaks = c(200, 600, 1500), name = "|dTE| (bp)") +
  scale_x_log10(breaks = c(30, 100, 300, 1000, 3000, 10000), labels = c("30", "100", "300", "1k", "3k", "10k")) +
  scale_y_continuous(breaks = 3:9, limits = c(2.6, 9.5)) +
  labs(
    tag = "A", title = "66 promoter TE-ASE candidate pairs (xylem 9 conditions)",
    subtitle = "pg8609 ranks #1 in minimum fragment depth among all 9/9-condition pairs",
    x = "Minimum total fragments across 27 libraries (log scale)",
    y = "Consistent biased conditions (out of 9)"
  ) +
  theme_pub(base_size = 6.7) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.8, "mm")) +
  guides(colour = guide_legend(nrow = 1), size = guide_legend(nrow = 1))

# --- Panel B: pg8609 absolute H1 vs H2 TPM across 9 conditions (27 libraries) ---
s10b <- read_tsv(file.path(OUT_TSV, "Table_S10B.tsv"), show_col_types = FALSE)

cond_ord <- c("control", "cold_short", "cold_prolonged", "drought_short", "drought_prolonged",
              "heat_short", "heat_prolonged", "salt_short", "salt_prolonged")
cond_lab <- c("Control", "Cold\nshort", "Cold\nprol.", "Drought\nshort", "Drought\nprol.",
              "Heat\nshort", "Heat\nprol.", "Salt\nshort", "Salt\nprol.")

s10b_long <- s10b %>%
  mutate(
    cond_f = factor(Condition_Group, levels = cond_ord, labels = cond_lab),
    x_num  = as.numeric(cond_f)
  ) %>%
  pivot_longer(cols = c(Salmon_H1_TPM, Salmon_H2_TPM), names_to = "hap", values_to = "TPM") %>%
  mutate(
    hap = ifelse(hap == "Salmon_H1_TPM", "H1 allele (empty junction)", "H2 allele (+296 bp LINE / MYB70)"),
    x_pos = x_num + ifelse(grepl("^H1", hap), -0.17, 0.17)
  )

s10b_pair <- s10b %>%
  mutate(
    cond_f = factor(Condition_Group, levels = cond_ord, labels = cond_lab),
    x_num  = as.numeric(cond_f),
    x1 = x_num - 0.17,
    x2 = x_num + 0.17
  )

s10b_med <- s10b_long %>%
  group_by(cond_f, hap, x_pos) %>%
  summarise(med_tpm = median(TPM), .groups = "drop")

pB <- ggplot() +
  geom_segment(data = s10b_pair, aes(x = x1, xend = x2, y = Salmon_H1_TPM, yend = Salmon_H2_TPM),
               colour = "#C8CDD2", linewidth = 0.38) +
  geom_point(data = s10b_long, aes(x = x_pos, y = TPM, colour = hap), size = 1.8, alpha = 0.85) +
  geom_segment(data = s10b_med, aes(x = x_pos - 0.11, xend = x_pos + 0.11, y = med_tpm, yend = med_tpm, colour = hap),
               linewidth = 0.95) +
  scale_colour_manual(
    values = c("H1 allele (empty junction)" = "#219FE2", "H2 allele (+296 bp LINE / MYB70)" = "#EF4359"),
    name = NULL
  ) +
  scale_x_continuous(breaks = 1:9, labels = cond_lab) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.08))) +
  labs(
    tag = "B", title = "pg8609 absolute allele expression (TPM) across 9 conditions",
    subtitle = "Paired lines connect H1 & H2 per library (n = 27); horizontal ticks = medians",
    x = NULL, y = "Salmon expression (TPM)"
  ) +
  theme_pub(base_size = 6.7) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(size = FONT_L4_DENSE)
  ) +
  guides(colour = guide_legend(nrow = 1))

# --- Panel C: pg8609 CDS schematic (6 SNPs) + per-SNP Q30 H2 fraction across 3 control libraries ---
s10c_snp <- read_tsv(file.path(OUT_TSV, "Table_S10C_PerSNP.tsv"), show_col_types = FALSE) %>%
  mutate(
    snp_short = sprintf("%s\npos %d (%s/%s)", sub("pg8609_", "", Marker_ID), CDS_Position_1based, H1_Allele, H2_Allele),
    rep_lab = recode(ENA_Run_Accession,
      "ERR1864465" = "Control Rep 1 (ERR1864465)",
      "ERR1864466" = "Control Rep 2 (ERR1864466)",
      "ERR1864467" = "Control Rep 3 (ERR1864467)"
    )
  )

snp_meta <- s10c_snp %>%
  distinct(Marker_ID, CDS_Position_1based, H1_Allele, H2_Allele, snp_short) %>%
  arrange(CDS_Position_1based)

s10c_snp$snp_short <- factor(s10c_snp$snp_short, levels = snp_meta$snp_short)

# CDS schematic (1,413 bp)
pC_cds <- ggplot() +
  geom_rect(aes(xmin = 1, xmax = 1413, ymin = 0.85, ymax = 1.15), fill = "#E6ECF2", colour = "#3B5B78", linewidth = 0.45) +
  geom_segment(data = snp_meta, aes(x = CDS_Position_1based, xend = CDS_Position_1based, y = 0.85, yend = 1.32),
               colour = "#EF4359", linewidth = 0.65) +
  geom_point(data = snp_meta, aes(x = CDS_Position_1based, y = 1.34), colour = "#EF4359", size = 2.0) +
  geom_text(data = snp_meta, aes(x = CDS_Position_1based, y = 1.56,
                                 label = paste0(sub("pg8609_", "", Marker_ID), "\n", CDS_Position_1based, " bp")),
            size = PT_L4, fontface = "bold", colour = COL_INK, lineheight = 0.9) +
  annotate("text", x = 0, y = 0.52, label = "ATG (1 bp)", hjust = 0, size = PT_L4, colour = "#555555") +
  annotate("text", x = 1413, y = 0.52, label = "Stop (1,413 bp)", hjust = 1, size = PT_L4, colour = "#555555") +
  annotate("text", x = 706, y = 1.0, label = "pg8609 (Potri.002G162400) coding sequence — 6 unique symmetric diagnostic SNPs",
           size = PT_L3, fontface = "italic", colour = "#2C3E50") +
  coord_cartesian(xlim = c(-20, 1435), ylim = c(0.35, 1.82), clip = "off") +
  labs(tag = "C", title = "Per-marker Q30 direct fragment verification across all 6 symmetric diagnostic coding SNPs (0 conflicting fragments)") +
  theme_void(base_size = 7.0) +
  theme(plot.tag = element_text(size = FONT_L1_TAG, face = "bold", colour = COL_INK), plot.title = element_text(size = FONT_L2_TITLE, face = "bold", hjust = 0, margin = margin(b = 2)))

pC_snp <- ggplot(s10c_snp, aes(x = snp_short, y = H2_Fraction_pct, colour = rep_lab)) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "#888888", linewidth = 0.35) +
  geom_hline(yintercept = 83.6, linetype = "dotted", colour = "#EF4359", linewidth = 0.45) +
  geom_errorbar(aes(ymin = H2_95CI_Low_pct, ymax = H2_95CI_High_pct),
                width = 0.16, linewidth = 0.42, position = position_dodge(width = 0.62)) +
  geom_point(size = 2.0, position = position_dodge(width = 0.62)) +
  geom_text(aes(y = 56.5, group = rep_lab, label = Informative_Fragments),
            position = position_dodge(width = 0.62), size = PT_L4, fontface = "bold", show.legend = FALSE) +
  annotate("text", x = 0.52, y = 56.5, label = "n =", hjust = 0, size = PT_L4, fontface = "bold", colour = "#555555") +
  scale_colour_manual(values = c("#EF4359", "#FF902A", "#8464E5"), name = "Control xylem library") +
  scale_y_continuous(limits = c(45, 100), breaks = seq(50, 100, 10)) +
  labs(
    x = "Symmetric coding diagnostic SNP (CDS 1-based coordinate, H1/H2 alleles)",
    y = "Direct Q30 H2 read fraction (%)"
  ) +
  theme_pub(base_size = 6.7) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(size = FONT_L3_STD)
  )

top_s11 <- (pA | pB) + plot_layout(widths = c(0.95, 1.15))
fig_s11 <- top_s11 / pC_cds / pC_snp + plot_layout(heights = c(1.15, 0.38, 0.92))

save_supp_fig(fig_s11, "FigureS11", width_mm = 192, height_mm = 232)
