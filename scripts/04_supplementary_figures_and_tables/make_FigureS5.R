# Figure S5: Five-reference robustness of 5-class SV structure, TE major class enrichment,
# and breakpoint edge clustering / interior depletion (S_REF2)

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")

cat("=== Generating Figure S5 ===\n")

ref_order <- c("PlasH1", "PtriH1", "PnigH1", "Pdav", "PeupH1")

# --- Panel A: 5-class structure across Record count, Variant bp, TE-supported bp ---
s2_str <- read_tsv(file.path(REF_DIR, "S_REF2_structure.tsv"), show_col_types = FALSE) %>%
  filter(query_panel == "common22", sv_analysis_type == "all",
         !candidate_class %in% c("inversion_branch", "unresolved")) %>%
  group_by(reference) %>%
  mutate(frac_te_bp = te_support_bp / sum(te_support_bp, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(
    cls_lab = recode(candidate_class,
      "single_element_boundary" = "SEB",
      "partial_element"         = "PE",
      "multi_element_segment"   = "MES",
      "te_within_larger_event"  = "TWL",
      "no_qualifying_element"   = "No qualifying TE"
    )
  )

cls_levels <- c("SEB", "PE", "MES", "TWL", "No qualifying TE")
cls_cols <- c(
  "SEB"              = "#EF4359",
  "PE"               = "#FF902A",
  "MES"              = "#219FE2",
  "TWL"              = "#8464E5",
  "No qualifying TE" = "#D0D4D9"
)

s2_long <- s2_str %>%
  select(reference, cls_lab,
         `Record count` = fraction_assessable_records,
         `Cumulative variant bp` = fraction_assessable_allelic_bp,
         `TE-supported bp` = frac_te_bp) %>%
  pivot_longer(cols = c(`Record count`, `Cumulative variant bp`, `TE-supported bp`),
               names_to = "metric", values_to = "frac") %>%
  mutate(
    reference = factor(reference, levels = rev(ref_order)),
    cls_lab   = factor(cls_lab, levels = rev(cls_levels)),
    metric    = factor(metric, levels = c("Record count", "Cumulative variant bp", "TE-supported bp")),
    pct       = 100 * frac
  )

mes_lbl <- s2_long %>%
  filter(cls_lab == "MES") %>%
  mutate(lbl = sprintf("MES %.1f%%", pct))

pA <- ggplot(s2_long, aes(x = pct, y = reference, fill = cls_lab)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.18) +
  geom_text(data = mes_lbl, aes(x = ifelse(metric == "Record count", 31, 50), y = reference, label = lbl),
            inherit.aes = FALSE, size = PT_L4, fontface = "bold", colour = "white") +
  facet_wrap(~ metric, ncol = 3) +
  scale_fill_manual(values = cls_cols, breaks = cls_levels, name = "Structure class") +
  scale_x_continuous(limits = c(0, 100.5), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(
    tag = "A", title = "Five-class non-inversion SV decomposition across five reference anchors (common 22 queries)",
    x = "Percentage (%)", y = NULL
  ) +
  theme_pub(base_size = 7.0) +
  theme(legend.position = "top", panel.spacing = unit(3, "mm"))

# --- Panel B: 4 structure modes x TE major classes log2(O/E) across 5 references ---
s2_cnt <- read_tsv(file.path(REF_DIR, "S_REF2_content.tsv"), show_col_types = FALSE) %>%
  filter(group %in% c("LTR", "LINE", "SINE", "Helitron", "Other DNA transposon", "Unclassified TE")) %>%
  mutate(
    reference = factor(reference, levels = ref_order),
    mode = recode(candidate_class,
      "single_element_boundary" = "SEB",
      "partial_element"         = "PE",
      "multi_element_segment"   = "MES",
      "te_within_larger_event"  = "TWL"
    ),
    mode = factor(mode, levels = c("SEB", "PE", "MES", "TWL")),
    grp_clean = recode(group,
      "Other DNA transposon" = "Other DNA",
      "Unclassified TE" = "Unclassified"
    ),
    grp_clean = factor(grp_clean, levels = rev(c("LTR", "LINE", "SINE", "Other DNA", "Helitron", "Unclassified"))),
    sig = !is.na(q) & q < 0.05
  )

pB <- ggplot(s2_cnt, aes(x = log2_ratio, y = grp_clean, colour = reference, shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.35) +
  geom_point(position = position_dodge(width = 0.55), size = 1.65, stroke = 0.4) +
  facet_wrap(~ mode, ncol = 2, scales = "free_x") +
  scale_colour_manual(values = PAL_REF[ref_order], name = "Reference") +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1), labels = c("TRUE" = "q < 0.05", "FALSE" = "ns"), name = "BH FDR") +
  labs(
    tag = "B", title = "TE major-class local-shift enrichment across 5 references",
    x = expression(log[2]*"(Observed / Expected share)"),
    y = NULL
  ) +
  theme_pub(base_size = 6.8) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(1, "mm"),
    panel.spacing = unit(2, "mm")
  ) +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

# --- Panel C: Breakpoint <=50 bp & strict TE-interior across 5 SV types x 5 references ---
s2_bp <- read_tsv(file.path(REF_DIR, "S_REF2_breakpoint.tsv"), show_col_types = FALSE) %>%
  filter(shift_window_bp == 1000000, metric %in% c("within_50bp", "strict_TE_inside_fraction")) %>%
  mutate(
    reference = factor(reference, levels = rev(ref_order)),
    sv_clean = recode(sv_analysis_type,
      "DEL" = "DEL", "INS" = "INS (pure)", "pure_INS" = "INS (pure)",
      "INS_replacement" = "INS (repl.)", "CXSV" = "CXSV", "INV" = "INV"
    ),
    sv_clean = factor(sv_clean, levels = c("DEL", "INS (pure)", "INS (repl.)", "CXSV", "INV")),
    metric_lab = factor(
      ifelse(metric == "within_50bp",
             "Within <=50 bp of TE boundary (%)",
             "Strict TE-interior breakpoints (%)"),
      levels = c("Within <=50 bp of TE boundary (%)", "Strict TE-interior breakpoints (%)")
    ),
    obs_pct = 100 * obs_share,
    lo_pct  = 100 * null_ref_lo,
    hi_pct  = 100 * null_ref_hi,
    oe_val  = obs_share / exp_share
  )

pC <- ggplot(s2_bp, aes(y = reference)) +
  geom_segment(aes(x = lo_pct, xend = hi_pct, yend = reference), colour = "#B8BDC2", linewidth = 2.6, lineend = "round") +
  geom_point(aes(x = obs_pct, colour = sv_clean), size = 1.9) +
  facet_grid(sv_clean ~ metric_lab, scales = "free_x") +
  scale_colour_manual(values = c(
    "DEL" = unname(PAL_SV["DEL"]),
    "INS (pure)" = unname(PAL_SV["INS"]),
    "INS (repl.)" = unname(PAL_SV["INS_replacement"]),
    "CXSV" = unname(PAL_SV["CXSV"]),
    "INV" = unname(PAL_SV["INV"])
  ), guide = "none") +
  labs(
    tag = "C", title = "Breakpoint boundary enrichment & interior depletion",
    subtitle = "Dot = observed; grey bar = +/-1 Mb null 95% range; DEL <=50 bp O/E = 1.67-1.77",
    x = "Breakpoint percentage (%)", y = NULL
  ) +
  theme_pub(base_size = 6.6) +
  theme(
    strip.text.y = element_text(size = FONT_L4_DENSE, angle = 0),
    strip.text.x = element_text(size = FONT_L4_DENSE),
    panel.spacing = unit(1.6, "mm"),
    axis.text.y = element_text(size = FONT_L4_DENSE)
  )

fig_s5 <- pA / (pB | pC) + plot_layout(heights = c(0.75, 1.45), widths = c(1.0, 1.15))
bottom_s5 <- (pB | pC) + plot_layout(widths = c(1.0, 1.15))
fig_s5 <- pA / bottom_s5 + plot_layout(heights = c(0.68, 1.52))

save_supp_fig(fig_s5, "FigureS5", width_mm = 192, height_mm = 248)
