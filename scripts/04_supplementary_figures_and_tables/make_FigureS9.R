# Figure S9: PlasH1 homologous promoter coverage (A), four other reference anchors
# substitutions vs anchored internal indels attribution (B), and 5-reference TE-SV share comparison (C)

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")

cat("=== Generating Figure S9 ===\n")

# --- Panel A: PlasH1 (26 queries) homologous promoter coverage composition ---
cov_plas <- read_tsv(file.path(DATA_DIR, "Figure6/E/E_Plas26_coverage_long.tsv"), show_col_types = FALSE) %>%
  mutate(
    query_f = factor(query, levels = unique(query[order(query_tree_order)])),
    comp_lab = recode(component,
      "paired_bp" = "Paired ACGT",
      "anchored_internal_indel_bp" = "Anchored internal indel",
      "unpaired_unresolved_bp" = "Unpaired or unresolved"
    ),
    comp_lab = factor(comp_lab, levels = c("Unpaired or unresolved", "Anchored internal indel", "Paired ACGT"))
  )

pA <- ggplot(cov_plas, aes(x = query_f, y = 100 * proportion, fill = comp_lab)) +
  geom_col(width = 0.74) +
  scale_fill_manual(
    values = c("Paired ACGT" = "#219FE2", "Anchored internal indel" = "#00AB91", "Unpaired or unresolved" = "#E2E5E9"),
    breaks = c("Paired ACGT", "Anchored internal indel", "Unpaired or unresolved"),
    name = "2 kb promoter base state"
  ) +
  scale_y_continuous(limits = c(0, 100.5), breaks = c(0, 50, 100), expand = c(0, 0)) +
  labs(
    tag = "A", title = "PlasH1-anchored homologous 2 kb promoter alignment coverage across 26 query assemblies (9,461 core orthologs)",
    x = NULL, y = "Observed ACGT (%)"
  ) +
  theme_pub(base_size = 6.6) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = FONT_L4_DENSE)
  )

# --- Panel B: Four other references (PtriH1, PnigH1, Pdav, PeupH1; 22 common queries) ---
den4 <- read_tsv(file.path(PROM_DIR, "E_supp_four_ref22_density_long.tsv"), show_col_types = FALSE) %>%
  mutate(
    reference = factor(reference, levels = c("PtriH1", "PnigH1", "Pdav", "PeupH1")),
    op_lab = ifelse(operation == "substitution",
                    "Substitutions / 1,000 paired ACGT",
                    "Anchored internal indels / 1,000 obs. ACGT"),
    op_lab = factor(op_lab, levels = c("Substitutions / 1,000 paired ACGT",
                                       "Anchored internal indels / 1,000 obs. ACGT")),
    seg_lab = recode(segment,
      "te_true_supported" = "TE-supported within TE-SV",
      "te_sv_remaining"   = "Other within TE-SV",
      "other_sv"          = "Other recorded SV",
      "sv_unresolved"     = "Unresolved SV status",
      "unrecorded"        = "Not overlapping SVs"
    ),
    seg_lab = factor(seg_lab, levels = c("Not overlapping SVs", "Unresolved SV status",
                                         "Other recorded SV", "Other within TE-SV",
                                         "TE-supported within TE-SV"))
  )

# Order queries consistently within each facet by tree order
q_ord_all <- den4 %>% distinct(query, query_tree_order) %>% arrange(query_tree_order) %>% pull(query) %>% unique()
den4 <- den4 %>% mutate(query_f = factor(query, levels = q_ord_all))

seg_cols <- c(
  "TE-supported within TE-SV" = "#EF4359",
  "Other within TE-SV"        = "#F5A5B6",
  "Other recorded SV"         = "#FF902A",
  "Unresolved SV status"      = "#7EB2DC",
  "Not overlapping SVs"       = "#D5D8DC"
)

pB <- ggplot(den4, aes(x = query_f, y = rate_per_1000, fill = seg_lab)) +
  geom_col(width = 0.74) +
  facet_grid(op_lab ~ reference, scales = "free") +
  scale_fill_manual(
    values = seg_cols,
    breaks = c("TE-supported within TE-SV", "Other within TE-SV", "Other recorded SV",
               "Unresolved SV status", "Not overlapping SVs"),
    name = "Attribution"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(
    tag = "B", title = "Promoter base substitutions vs. anchored internal indels across four alternative reference anchors (common 22 queries)",
    x = "Query assembly (ordered by tree)", y = "Rate per 1,000 bases"
  ) +
  theme_pub(base_size = 6.4) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = FONT_L4_DENSE),
    strip.text.x = element_text(size = FONT_L3_STD, face = "bold"),
    strip.text.y = element_text(size = FONT_L4_DENSE),
    panel.spacing = unit(1.8, "mm"),
    legend.text = element_text(size = FONT_L4_DENSE)
  ) +
  guides(fill = guide_legend(nrow = 1))

# --- Panel C: Direct 5-reference comparison of TE-SV share in anchored indels vs substitutions ---
p_plas <- read_tsv(file.path(DATA_DIR, "Figure6/E/E_Plas26_pairs.tsv"), show_col_types = FALSE) %>%
  transmute(
    reference = "PlasH1 (26 q)",
    query,
    Subst_TE_SV_pct = 100 * X_te_sv / X,
    Indel_TE_SV_pct = 100 * gap_te_sv / anchored_internal_indel_bp
  )
p_oth4 <- read_tsv(file.path(PROM_DIR, "E_supp_four_ref22_pairs.tsv"), show_col_types = FALSE) %>%
  transmute(
    reference = paste0(reference, " (22 q)"),
    query,
    Subst_TE_SV_pct = 100 * X_te_sv / X,
    Indel_TE_SV_pct = 100 * gap_te_sv / anchored_internal_indel_bp
  )

p5_long <- bind_rows(p_plas, p_oth4) %>%
  pivot_longer(cols = c(Subst_TE_SV_pct, Indel_TE_SV_pct), names_to = "type", values_to = "pct") %>%
  mutate(
    reference = factor(reference, levels = c("PlasH1 (26 q)", "PtriH1 (22 q)", "PnigH1 (22 q)", "Pdav (22 q)", "PeupH1 (22 q)")),
    type = ifelse(type == "Indel_TE_SV_pct", "Anchored internal indels", "Base substitutions"),
    type = factor(type, levels = c("Base substitutions", "Anchored internal indels"))
  )

pC <- ggplot(p5_long, aes(x = reference, y = pct, fill = type)) +
  geom_boxplot(position = position_dodge(width = 0.72), width = 0.56, outlier.shape = NA, alpha = 0.85, linewidth = 0.35) +
  geom_point(aes(colour = type), position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.72),
             size = 1.0, alpha = 0.75) +
  scale_fill_manual(values = c("Base substitutions" = "#76DBC8", "Anchored internal indels" = "#EF4359"), name = NULL) +
  scale_colour_manual(values = c("Base substitutions" = "#007A68", "Anchored internal indels" = "#A61C2E"), guide = "none") +
  scale_y_continuous(limits = c(0, 72), breaks = seq(0, 70, 15)) +
  labs(
    tag = "C", title = "TE-associated SV share in anchored internal indels consistently exceeds substitutions by 2-7x across all five references",
    x = NULL, y = "TE-associated SV share (%)"
  ) +
  theme_pub(base_size = 6.6) +
  theme(legend.position = "top")

fig_s9 <- pA / pB / pC + plot_layout(heights = c(0.68, 1.55, 0.85))

save_supp_fig(fig_s9, "FigureS9", width_mm = 192, height_mm = 262)
