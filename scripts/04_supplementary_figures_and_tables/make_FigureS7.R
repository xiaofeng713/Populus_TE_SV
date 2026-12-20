# Figure S7: Five-reference TE family Pareto concentration, fixed-40 direction agreement,
# benchmark model cross-reference log2(O/E), and content-stratum concentration (S_REF3)

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")

cat("=== Generating Figure S7 ===\n")

ref_order <- c("PlasH1", "PtriH1", "PnigH1", "Pdav", "PeupH1")

# --- Panel A: Five-reference Pareto cumulative contribution curves ---
cc  <- read_tsv(file.path(REF_DIR, "S_REF3_contribution_curve.tsv"), show_col_types = FALSE) %>%
  mutate(reference = factor(reference, levels = ref_order))
cs  <- read_tsv(file.path(REF_DIR, "S_REF3_contribution_summary.tsv"), show_col_types = FALSE)

# Downsample smoothly along rank for crisp vector output
cc_thin <- cc %>%
  group_by(reference) %>%
  filter(rank <= 100 | rank %% 20 == 0 | rank == max(rank)) %>%
  ungroup()

cs_annot <- cs %>%
  filter(metric %in% c("top40", "reach_50pct")) %>%
  select(reference, metric, n_models, bp_share) %>%
  pivot_wider(names_from = metric, values_from = c(n_models, bp_share)) %>%
  mutate(
    reference = factor(reference, levels = ref_order),
    lbl = sprintf("%s: Top40 = %.1f%%, 50%% at %d models", reference, 100 * bp_share_top40, n_models_reach_50pct)
  ) %>%
  arrange(reference)

pA <- ggplot(cc_thin, aes(x = rank, y = 100 * cum_share_total_TE_bp, colour = reference)) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "#999999", linewidth = 0.35) +
  geom_vline(xintercept = 40, linetype = "dotted", colour = "#666666", linewidth = 0.35) +
  geom_line(linewidth = 0.72, alpha = 0.92) +
  annotate("label", x = 5500, y = 4, hjust = 1, vjust = 0, size = PT_L4, lineheight = 1.12,
           colour = COL_INK, fill = "#FFFFFFEE", label.size = 0.2,
           label = paste(cs_annot$lbl, collapse = "\n")) +
  scale_colour_manual(values = PAL_REF[ref_order], name = "Reference") +
  scale_x_log10(breaks = c(1, 10, 40, 166, 1000, 6000), labels = c("1", "10", "40", "166", "1,000", "6,000")) +
  scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, 25)) +
  labs(
    tag = "A", title = "Pareto concentration of family TE support (5 references)",
    x = "TE family model rank (log scale)",
    y = "Cumulative TE-supported SV bp (%)"
  ) +
  theme_pub(base_size = 6.8) +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 1))

# --- Panel B: Fixed-40 (160 slots) direction agreement + 6 benchmark models across 5 references ---
rob_cell <- read_tsv(file.path(REF_DIR, "S_REF3_matched_effect_per_cell_robustness.tsv"), show_col_types = FALSE) %>%
  filter(group == "all") %>%
  mutate(
    mode = recode(candidate_class,
      "single_element_boundary" = "SEB",
      "partial_element"         = "PE",
      "multi_element_segment"   = "MES",
      "te_within_larger_event"  = "TWL"
    ),
    mode = factor(mode, levels = c("SEB", "PE", "MES", "TWL")),
    agree_cat = case_when(
      n_ref_direction_evaluable < 5 ~ "Incomplete / NA in >=1 ref",
      n_ref_same_direction_as_Plas == 5 ~ "5/5 same direction",
      n_ref_same_direction_as_Plas == 4 ~ "4/5 same direction",
      TRUE ~ "<=3/5 same direction"
    ),
    agree_cat = factor(agree_cat, levels = c("5/5 same direction", "4/5 same direction", "<=3/5 same direction", "Incomplete / NA in >=1 ref"))
  )

agree_sum <- rob_cell %>%
  count(mode, agree_cat) %>%
  group_by(mode) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

pB1 <- ggplot(agree_sum, aes(x = mode, y = n, fill = agree_cat)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = ifelse(n >= 4, n, "")), position = position_stack(vjust = 0.5),
            size = PT_L4, fontface = "bold", colour = "white") +
  scale_fill_manual(values = c(
    "5/5 same direction" = "#219FE2",
    "4/5 same direction" = "#76DBC8",
    "<=3/5 same direction" = "#FF902A",
    "Incomplete / NA in >=1 ref" = "#B9B9BD"
  ), name = NULL) +
  scale_y_continuous(limits = c(0, 42), expand = c(0, 0)) +
  labs(
    tag = "B", title = "Fixed-40 direction agreement (160 slots)",
    x = NULL, y = "Slots (out of 40/mode)"
  ) +
  theme_pub(base_size = 6.8) +
  theme(legend.position = "bottom", legend.text = element_text(size = FONT_L4_DENSE)) +
  guides(fill = guide_legend(nrow = 2))

# Benchmark models cross-reference scatter
bench_ids <- c("panTE_00004716", "panTE_00007530", "panTE_00008430",
               "panTE_00000184", "panTE_00006851", "panTE_00003633")
mnames <- read_tsv(file.path(DATA_DIR, "Figure4/model_names.tsv"), show_col_types = FALSE) %>%
  select(model_id, display_name)

me_df <- read_tsv(file.path(REF_DIR, "S_REF3_matched_effect.tsv"), show_col_types = FALSE) %>%
  filter(fixed40 == TRUE, model_id %in% bench_ids) %>%
  left_join(mnames, by = "model_id") %>%
  mutate(
    reference = factor(reference, levels = ref_order),
    mode = recode(candidate_class,
      "single_element_boundary" = "SEB",
      "partial_element"         = "PE",
      "multi_element_segment"   = "MES",
      "te_within_larger_event"  = "TWL"
    ),
    mode = factor(mode, levels = c("SEB", "PE", "MES", "TWL")),
    display_name = factor(display_name, levels = rev(c("Gypsy-04716", "Gypsy-07530", "Copia-08430",
                                                       "Gypsy-00184", "Gypsy-06851", "Unclassified-03633"))),
    is_na = is.na(log2_ratio)
  )

pB2 <- ggplot(filter(me_df, !is_na), aes(x = log2_ratio, y = display_name, colour = reference)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.35) +
  geom_point(position = position_dodge(width = 0.52), size = 1.7, alpha = 0.92) +
  facet_wrap(~ mode, ncol = 4, scales = "free_x") +
  scale_colour_manual(values = PAL_REF[ref_order], name = "Reference") +
  labs(
    tag = "C", title = "Benchmark TE family structural preferences across five references (NA omitted, not imputed as 0)",
    x = expression(log[2]*"(Observed / Expected share)"),
    y = NULL
  ) +
  theme_pub(base_size = 6.8) +
  theme(legend.position = "none", panel.spacing = unit(2, "mm"))

# --- Panel D: Content-stratum concentration check ---
strat_df <- read_tsv(file.path(REF_DIR, "S_REF3_concentration_by_content_stratum.tsv"), show_col_types = FALSE) %>%
  filter(model_set %in% c("fixed_Plas40", "own_top40")) %>%
  mutate(
    reference = factor(reference, levels = ref_order),
    stratum = factor(content_length_stratum, levels = c("lt1kb", "1_to_lt10kb", "ge10kb"),
                     labels = c("<1 kb", "1-10 kb", ">=10 kb")),
    branch = paste0(sv_analysis_type, " (", sequence_side, ")"),
    mset = ifelse(model_set == "fixed_Plas40", "Fixed Plas40", "Own Top40")
  )

pD <- ggplot(strat_df %>% filter(mset == "Fixed Plas40"),
             aes(x = stratum, y = 100 * share_of_stratum_TE_bp, fill = reference)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  facet_wrap(~ branch, ncol = 4, scales = "free_y") +
  scale_fill_manual(values = PAL_REF[ref_order], name = "Reference") +
  labs(
    tag = "D", title = "Fixed-Plas40 share of TE-supported bp stratified by SV branch, sequence side, and content length",
    x = "Variant content length stratum",
    y = "Fixed-Plas40 share of stratum TE bp (%)"
  ) +
  theme_pub(base_size = 6.5) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = FONT_L4_DENSE),
    panel.spacing = unit(1.8, "mm")
  ) +
  guides(fill = guide_legend(nrow = 1))

top_s7 <- wrap_elements(full = (pA | pB1) + plot_layout(widths = c(1.15, 0.95)))
fig_s7 <- top_s7 / wrap_elements(full = pB2) / wrap_elements(full = pD) + plot_layout(heights = c(0.95, 0.75, 1.0))

save_supp_fig(fig_s7, "FigureS7", width_mm = 192, height_mm = 252)
