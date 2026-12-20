# Figure S8: Deletion endpoint TE-edge clustering across 5 covariate models (A),
# 4 deletion length strata 11-bin profiles (B), and crossing deletion outside non-TE excised span (C)

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")
suppressPackageStartupMessages(library(data.table))

cat("=== Generating Figure S8 ===\n")

# --- Panel A: All 5 covariate-matched models across 11 ordered distance bins ---
eff <- read_tsv(file.path(DATA_DIR, "Figure5/data/effects.tsv"), show_col_types = FALSE)

bin11_keys <- c("inside_gt500", "inside_101_500", "inside_51_100", "inside_11_50", "inside_1_10",
                "zero", "outside_1_10", "outside_11_50", "outside_51_100", "outside_101_500", "outside_gt500")
bin11_labs <- c(">500\nin", "101-500\nin", "51-100\nin", "11-50\nin", "1-10\nin",
                "0 bp\n(Edge)", "1-10\nout", "11-50\nout", "51-100\nout", "101-500\nout", ">500\nout")

mod_specs <- tibble(
  class = c("all", "all", "other", "other", "other"),
  model = c("local", "joint", "local", "joint", "joint_class"),
  label = c("All / local (n=212,374)", "All / flank+local", "Other / local (n=195,847)",
            "Other / flank", "Other / joint (primary)")
)

eff_a <- eff %>%
  inner_join(mod_specs, by = c("class", "model")) %>%
  filter(bin %in% bin11_keys) %>%
  mutate(
    bin_f = factor(bin, levels = bin11_keys, labels = bin11_labs),
    label = factor(label, levels = mod_specs$label)
  )

mod_cols <- c(
  "All / local (n=212,374)"    = "#B9B9BD",
  "All / flank+local"          = "#8464E5",
  "Other / local (n=195,847)"  = "#FF902A",
  "Other / flank"              = "#00AB91",
  "Other / joint (primary)"    = "#EF4359"
)

pA <- ggplot(eff_a, aes(x = bin_f, y = oe, colour = label, group = label)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "#666666", linewidth = 0.35) +
  geom_errorbar(aes(ymin = jackkn_lo, ymax = jackkn_hi), width = 0.16, linewidth = 0.32,
                position = position_dodge(width = 0.32), alpha = 0.85) +
  geom_line(linewidth = 0.65, position = position_dodge(width = 0.32)) +
  geom_point(size = 1.55, position = position_dodge(width = 0.32)) +
  scale_colour_manual(values = mod_cols, name = "Control tier") +
  scale_y_log10(breaks = c(0.5, 1, 2, 4, 6, 10), labels = c("0.5", "1", "2", "4", "6", "10")) +
  labs(
    tag = "A", title = "Deletion endpoint O/E profiles across 11 TE-edge distance bins under progressive covariate controls",
    subtitle = "Error bars show 19-chromosome leave-one-out jackknife 95% CI; exact 0-bp edge drops from 9.39 (All/local) to 5.68 (Other/joint)",
    x = "Distance to nearest merged non-RNA TE support edge",
    y = "Observed / Expected ratio (log scale)"
  ) +
  theme_pub(base_size = 6.9) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(size = FONT_L4_DENSE),
    legend.text = element_text(size = FONT_L4_DENSE)
  ) +
  guides(colour = guide_legend(nrow = 1))

# --- Panel B: Other/joint 11-bin O/E profiles stratified by the 4 deletion length strata ---
ev_dt <- fread(file.path(DATA_DIR, "Figure5/data/paired_null_summary_by_event.tsv.gz"))
ev_oj <- ev_dt[class == "other" & model == "joint_class" & bin %in% bin11_keys]
ev_oj[, del_len := as.numeric(sub(".*_", "", record_id))]
ev_oj[, len_bin := fifelse(del_len <= 100, "50-100 bp",
                   fifelse(del_len <= 1000, "101-1,000 bp",
                   fifelse(del_len <= 5000, "1,001-5,000 bp", ">5,000 bp")))]

# Aggregate weighted O, E and compute LOO chromosome jackknife 95% CI per length stratum x bin
len_bin_sum <- ev_oj[, .(O = sum(obs), E = sum(exp)), by = .(len_bin, bin)]
len_bin_sum[, oe := O / E]

# Compute jackknife CI via leave-one-chromosome-out
chr_agg <- ev_oj[, .(Oc = sum(obs), Ec = sum(exp)), by = .(len_bin, bin, chrom)]
jk_ci <- chr_agg[, {
  totO <- sum(Oc); totE <- sum(Ec)
  n_c <- .N
  loo_log <- log((totO - Oc) / (totE - Ec))
  se_log <- sqrt(((n_c - 1) / n_c) * sum((loo_log - mean(loo_log))^2))
  mu_log <- log(totO / totE)
  .(lo = exp(mu_log - 1.96 * se_log), hi = exp(mu_log + 1.96 * se_log))
}, by = .(len_bin, bin)]

bin11_compact <- c(">500 in", "101-500 in", "51-100 in", "11-50 in", "1-10 in",
                   "0 bp", "1-10 out", "11-50 out", "51-100 out", "101-500 out", ">500 out")

len_plot <- as_tibble(merge(len_bin_sum, jk_ci, by = c("len_bin", "bin"))) %>%
  mutate(
    len_bin = factor(len_bin, levels = c("50-100 bp", "101-1,000 bp", "1,001-5,000 bp", ">5,000 bp")),
    bin_f   = factor(bin, levels = bin11_keys, labels = bin11_compact)
  )

pB <- ggplot(len_plot, aes(x = bin_f, y = oe, group = 1)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "#888888", linewidth = 0.35) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = PAL_SV["DEL"], alpha = 0.20) +
  geom_line(colour = PAL_SV["DEL"], linewidth = 0.65) +
  geom_point(colour = PAL_SV["DEL"], size = 1.35) +
  facet_wrap(~ len_bin, ncol = 2, scales = "free_y") +
  labs(
    tag = "B", title = "Other / joint distance profiles by deletion length stratum",
    subtitle = "Shaded band = 19-chr jackknife 95% CI",
    x = "Distance to TE support edge",
    y = "Observed / Expected (O/E)"
  ) +
  theme_pub(base_size = 6.6) +
  theme(
    axis.text.x = element_text(size = FONT_L4_DENSE, angle = 45, hjust = 1),
    panel.spacing = unit(1.8, "mm")
  )

# --- Panel C: Outside non-TE excised sequence span (Observed vs Matched control) ---
xsum <- read_tsv(file.path(DATA_DIR, "Figure5/followup_crossing/summary.tsv"), show_col_types = FALSE)
xev  <- fread(file.path(DATA_DIR, "Figure5/followup_crossing/event_comparisons.tsv.gz"))

# Overall any crossing + single-edge from summary.tsv + subtype decomposition from event_comparisons
# Weighted mean outside non-TE span for observed vs expected within each crossing subtype
any_row  <- xsum %>% filter(metric == "any_out_bp")
sing_row <- xsum %>% filter(metric == "single_out_bp")
cond_row <- xsum %>% filter(metric == "conditional_out_bp")

# Compute weighted mean of obs_any_out_bp vs exp_any_out_bp stratified by observed crossing subtype
sub_df <- as_tibble(xev) %>%
  mutate(
    obs_type = case_when(
      obs_single == 1 ~ "Single-\nedge",
      obs_multiple == 1 ~ "Multiple-\nedge",
      obs_shortgap_cross == 1 ~ "Short-\ngap",
      TRUE ~ "Non-crossing"
    )
  ) %>%
  filter(obs_type != "Non-crossing") %>%
  group_by(obs_type) %>%
  summarise(
    n_events = n(),
    obs_mean = weighted.mean(obs_any_out_bp, weight, na.rm = TRUE),
    exp_mean = weighted.mean(exp_any_out_bp, weight, na.rm = TRUE),
    .groups = "drop"
  )

c_bars <- bind_rows(
  tibble(
    group = "All crossing\n(n = 669)",
    Observed = any_row$observed,
    `Matched control` = any_row$expected,
    diff_lbl = sprintf("\u0394 = %.1f bp\n[%.1f, %.1f]", any_row$difference, any_row$lo, any_row$hi)
  ),
  tibble(
    group = "Conditional\n(crossing)",
    Observed = cond_row$observed,
    `Matched control` = cond_row$expected,
    diff_lbl = sprintf("\u0394 = %.1f bp\n[%.1f, %.1f]", cond_row$difference, cond_row$lo, cond_row$hi)
  ),
  sub_df %>%
    transmute(
      group = obs_type,
      Observed = obs_mean,
      `Matched control` = exp_mean,
      diff_lbl = sprintf("\u0394 = %.1f bp\n(n = %d)", obs_mean - exp_mean, n_events)
    )
) %>%
  mutate(group = factor(group, levels = c("All crossing\n(n = 669)", "Conditional\n(crossing)",
                                          "Single-\nedge", "Multiple-\nedge", "Short-\ngap")))

c_long <- c_bars %>%
  select(group, Observed, `Matched control`) %>%
  pivot_longer(cols = c(Observed, `Matched control`), names_to = "series", values_to = "bp") %>%
  mutate(series = factor(series, levels = c("Observed", "Matched control")))

c_lbl <- c_bars %>%
  mutate(y_top = pmax(Observed, `Matched control`) + 16)

pC <- ggplot(c_long, aes(x = group, y = bp, fill = series)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.60) +
  geom_text(aes(label = sprintf("%.1f", bp)), position = position_dodge(width = 0.68),
            vjust = -0.35, size = PT_L4, colour = COL_INK) +
  geom_text(data = c_lbl, aes(x = group, y = y_top + 18, label = diff_lbl),
            inherit.aes = FALSE, size = PT_L4, fontface = "bold", colour = "#B2182B", lineheight = 0.95) +
  scale_fill_manual(values = c("Observed" = unname(PAL_TE["Gypsy"]), "Matched control" = "#B9B9BD"), name = NULL) +
  scale_y_continuous(limits = c(0, 345), expand = c(0, 0)) +
  labs(
    tag = "C", title = "Non-TE sequence excised outside TE zones (101-1,000 bp)",
    subtitle = "Observed crossing deletions excise 39.8 bp less flanking non-TE DNA than controls",
    x = NULL,
    y = "Weighted mean outside non-TE span (bp)"
  ) +
  theme_pub(base_size = 6.6) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(size = FONT_L4_DENSE)
  )

bottom_s8 <- (pB | pC) + plot_layout(widths = c(1.1, 0.95))
fig_s8 <- pA / bottom_s8 + plot_layout(heights = c(0.92, 1.15))

save_supp_fig(fig_s8, "FigureS8", width_mm = 192, height_mm = 238)
