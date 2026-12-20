# Panel F | breakpoint distance to the nearest candidate-element boundary
#
# Sources:
#   breakpoint_ecdf.tsv      observed and mean-null CDF, 1 Mb window (primary)
#   breakpoint_summary.tsv   median distance, observed vs mean null
#   breakpoint_thresholds.tsv fraction within 10/50/100/500/1,000 bp; the 50 bp
#                            row at 1 Mb is the pre-specified primary comparison
#   breakpoint_inside.tsv    strict interior fraction (both flanking bases
#                            supported), a different question from "near a boundary"
#
# The null range columns are the 95 % spread of the random-shift statistic, not
# a confidence interval of the observed effect, so they are drawn as a null
# reference band/segment and never as error bars on the observed point.
#
# Pure INS contributes one reference landing point per record; the other
# branches contribute paired breakpoints, so n_breakpoints is not comparable
# across branches and is printed instead of compared.

source(Sys.getenv("FIG3_SCRIPTS",
  "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/03_Figures/Figure3_v003/scripts/common.R"))

W <- 1000000
for (k in c("bp_ecdf", "bp_summary", "bp_threshold", "bp_inside"))
  need_cols(read_pkg(k), c("sv_type", "window_bp"), k)
ec <- read_pkg("bp_ecdf")[window_bp == W]
su <- read_pkg("bp_summary")[window_bp == W]
thr <- read_pkg("bp_threshold")[window_bp == W]
inb <- read_pkg("bp_inside")[window_bp == W]
need_levels(ec$sv_type, SV5_ORDER, "10_断点距离CDF sv_type")

for (dt in list(ec, su, thr, inb)) dt[, sv_type := factor(sv_type, levels = SV5_ORDER)]
setorder(ec, sv_type, distance_bp)

# ---- F1: CDF ----
ec[, x := distance_bp + 1]           # keep distance 0 on the log axis
# the null mean can overshoot 1 by floating-point error (~1e-15); clamp so the
# rows are not dropped by the 0-1 scale limits
ec[, null_cdf_mean := pmin(as.numeric(null_cdf_mean), 1)]
pF1 <- ggplot(ec, aes(x = x, y = obs_cdf, colour = sv_type)) +
  geom_line(linewidth = 0.42) +
  geom_line(aes(y = null_cdf_mean), linewidth = 0.34, linetype = "22", alpha = 0.85) +
  scale_colour_manual(values = SV_COL[SV5_ORDER], breaks = SV5_ORDER,
                      labels = SV5_LAB[SV5_ORDER]) +
  # PLOT-005 fix (2026-11-09): the curve uses x = distance + 1 so that distance 0
  # can sit on the log axis; the breaks now use the same +1 shift. Previously the
  # tick labelled "10" sat at x = 10, i.e. at a true distance of 9 bp.
  scale_x_log10(limits = c(1, 1.05e6),
                breaks = c(1, 11, 101, 1001, 10001, 100001, 1000001),
                labels = c("0", "10", "100", "1k", "10k", "100k", "1M"),
                expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                     labels = c("0", "50", "100"), expand = c(0, 0.01)) +
  labs(x = "Distance from breakpoint to nearest element boundary (bp)",
       y = "Cumulative share of breakpoints (%)",
       title = "F  Breakpoints sit closer to element boundaries than chance") +
  th + theme(legend.position = c(0.015, 0.985), legend.justification = c(0, 1),
             legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
             legend.key.height = unit(5.6, "pt"),
             legend.text = element_text(size = 5.2),
             axis.title = element_text(size = 5.9))

# ---- F2: median distance ----
su[, `:=`(obs_median_bp = as.numeric(obs_median_bp),
          null_median_mean_bp = as.numeric(null_median_mean_bp),
          null_median_lower = as.numeric(null_median_lower),
          null_median_upper = as.numeric(null_median_upper))]
pF2 <- ggplot(su, aes(y = sv_type)) +
  geom_segment(aes(x = null_median_lower, xend = null_median_upper,
                   yend = sv_type), linewidth = 1.5, colour = "grey78") +
  geom_point(aes(x = null_median_mean_bp), shape = 124, size = 2.1, colour = "grey35") +
  geom_point(aes(x = obs_median_bp, colour = sv_type), size = 1.5) +
  geom_text(aes(x = obs_median_bp, label = sprintf("%.0f", obs_median_bp)),
            vjust = -0.6, size = 1.9, colour = "grey15") +
  scale_colour_manual(values = SV_COL[SV5_ORDER], guide = "none") +
  scale_y_discrete(labels = SV5_LAB[SV5_ORDER]) +
  scale_x_continuous(limits = c(80, 360), breaks = c(100, 200, 300)) +
  labs(x = "Median distance (bp)", y = NULL) +
  th + theme(axis.text.y = element_text(size = 5.2),
             axis.text.x = element_text(size = 5),
             axis.title.x = element_text(size = 5.4),
             plot.margin = margin(2, 3, 2, 1, "pt"))

# ---- F3: fraction within 50 bp (primary) ----
# W-03 fix (2026-11-09): the axis said "(%)" while the values were 0-1 fractions.
# Values are now multiplied by 100 so ticks, labels and axis title agree, and
# the style matches F1 (0/50/100 over a 0-1 cumulative share).
th50 <- thr[threshold_bp == 50]
th50[, `:=`(obs_fraction = as.numeric(obs_fraction),
            null_fraction = as.numeric(null_fraction),
            null_lower = as.numeric(null_lower), null_upper = as.numeric(null_upper))]
th50[, `:=`(obs_pct = 100 * obs_fraction, null_pct = 100 * null_fraction,
            null_lo_pct = 100 * null_lower, null_hi_pct = 100 * null_upper)]
pF3 <- ggplot(th50, aes(y = sv_type)) +
  geom_segment(aes(x = null_lo_pct, xend = null_hi_pct, yend = sv_type),
               linewidth = 1.5, colour = "grey78") +
  geom_point(aes(x = null_pct), shape = 124, size = 2.1, colour = "grey35") +
  geom_point(aes(x = obs_pct, colour = sv_type), size = 1.5) +
  geom_text(aes(x = obs_pct, label = sprintf("%.1f", obs_pct)),
            vjust = -0.6, size = 1.9, colour = "grey15") +
  scale_colour_manual(values = SV_COL[SV5_ORDER], guide = "none") +
  scale_y_discrete(labels = SV5_LAB[SV5_ORDER]) +
  scale_x_continuous(limits = c(14, 40), breaks = c(20, 30, 40)) +
  labs(x = "Breakpoints within 50 bp (%)", y = NULL) +
  th + theme(axis.text.y = element_text(size = 5.2),
             axis.text.x = element_text(size = 5),
             axis.title.x = element_text(size = 5.4),
             plot.margin = margin(2, 3, 2, 1, "pt"))

# ---- F4: strict interior ----
inb[, `:=`(obs = as.numeric(obs_strict_interior_fraction),
           nul = as.numeric(null_fraction))]
# W-03 fix: same percent conversion as F3
inb[, `:=`(obs_pct = 100 * obs, nul_pct = 100 * nul)]
pF4 <- ggplot(inb, aes(y = sv_type)) +
  geom_point(aes(x = nul_pct), shape = 124, size = 2.1, colour = "grey35") +
  geom_segment(aes(x = nul_pct, xend = obs_pct, yend = sv_type), linewidth = 0.4,
               colour = "grey60", arrow = arrow(length = unit(1.2, "pt"), type = "open")) +
  geom_point(aes(x = obs_pct, colour = sv_type), size = 1.5) +
  geom_text(aes(x = obs_pct, label = sprintf("%.1f", obs_pct)), vjust = -0.6,
            size = 1.9, colour = "grey15") +
  scale_colour_manual(values = SV_COL[SV5_ORDER], guide = "none") +
  scale_y_discrete(labels = SV5_LAB[SV5_ORDER]) +
  # upper limit must cover the highest null marker (INV 64.2 %), otherwise that
  # reference point falls outside the panel and the arrow starts at the edge
  scale_x_continuous(limits = c(15, 68), breaks = c(20, 40, 60)) +
  labs(x = "Both flanking bases supported (%)", y = NULL) +
  th + theme(axis.text.y = element_text(size = 5.2),
             axis.text.x = element_text(size = 5),
             axis.title.x = element_text(size = 5.4),
             plot.margin = margin(2, 3, 2, 1, "pt"))

# No caption block: "solid = observed / dashed = null mean" is readable from the
# two curve styles and the remaining key (grey bar = 95 % null range, grey tick
# = null mean, arrow = null mean -> observed) belongs to the manuscript caption,
# which is where the rest of the panel's explanation already lives.
pF <- pF1 / (pF2 | pF3 | pF4) + plot_layout(heights = c(1.35, 0.8))

save_panel(flush_assembly(pF), "F_breakpoint", 183, 92)

cat("\nprimary (50 bp, 1 Mb window):\n")
print(th50[, .(sv_type, obs = round(obs_fraction, 3), nul = round(null_fraction, 3),
               ratio = round(obs_fraction / null_fraction, 2), q = q_p_two_sided)])
cat("\nstrict interior:\n")
print(inb[, .(sv_type, obs = round(obs, 3), nul = round(nul, 3),
              ratio = round(obs / nul, 2), q = q_p_two_sided)])
