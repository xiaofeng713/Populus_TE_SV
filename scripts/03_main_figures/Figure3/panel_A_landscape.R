# Panel A | genome-wide landscape of TE-SV structural classes
#
# Source: window_counts_long.tsv (0-based 1 Mb windows; five classes, INV and
# unresolved stored separately). The table has no chromosome-length column, so
# the concatenated axis is built from 1 Mb window slots: each chromosome
# contributes one slot per observed window, contiguous from 0. The final slot of
# a chromosome stands for its true (shorter) terminal interval.
#
# INV is excluded from the stack (no differential sequence; it belongs to the
# breakpoint panel) and is accounted for in the manuscript caption instead of
# being dropped silently. The TE-involvement track also excludes INV from
# numerator and denominator, as the handoff requires.

source(Sys.getenv("FIG3_SCRIPTS",
  "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/03_Figures/Figure3_v003/scripts/common.R"))

d <- read_pkg("windows")
need_cols(d, c("chrom", "window_start0", "candidate_class", "n_records",
               "n_any_te_support"), "04_染色体窗口")
d[, `:=`(window_start0 = as.integer(window_start0),
         n_records = as.integer(n_records),
         n_any_te_support = as.integer(n_any_te_support))]

chr <- d[, .(n_win = max(window_start0) / 1e6 + 1), by = chrom][order(chrom)]
chr[, n_win := as.integer(n_win)]
chr[, off := c(0, cumsum(n_win)[-length(n_win)])]
chr[, mid := off + n_win / 2]
TOT <- sum(chr$n_win)

d <- merge(d, chr[, .(chrom, off)], by = "chrom")
# PLOT-002 fix (2026-11-09): x is the window CENTRE (slot + 0.5) and every bar
# spans [x-0.5, x+0.5) = [slot, slot+1). With x at the slot start the first bar
# of the first chromosome ran from -0.5, fell outside limits = c(0, TOT), and
# all five of its rows were dropped by the scale (the 1,371-record window was
# never drawn). Centring the bars keeps every window inside the limits.
d[, x := off + window_start0 / 1e6 + 0.5]

N_INV <- d[candidate_class == "inversion_branch", sum(n_records)]
N_UNRES <- d[candidate_class == "unresolved", sum(n_records)]
N_STACK <- d[!candidate_class %in% c("inversion_branch", "unresolved"), sum(n_records)]

# ---- upper: stacked record counts by class ----
cnt <- d[!candidate_class %in% c("inversion_branch", "unresolved"),
         .(n = sum(n_records)), by = .(chrom, x, candidate_class)]
need_levels(cnt$candidate_class, CLASS_ORDER, "04_染色体窗口 candidate_class")
cnt[, cls := factor(candidate_class, levels = CLASS_ORDER)]

pA1 <- ggplot(cnt, aes(x = x, y = n, fill = cls)) +
  geom_col(width = 1, position = position_stack(reverse = TRUE),
           colour = "grey72", linewidth = 0.045) +
  geom_vline(xintercept = chr$off[-1], linewidth = 0.18, colour = "grey80") +
  scale_fill_manual(values = CLASS_COL[CLASS_ORDER],
                    breaks = CLASS_ORDER, labels = CLASS_LAB[CLASS_ORDER],
                    drop = FALSE) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, TOT)) +
  # PLOT-001 fix (2026-11-09): linear counts, no transformation. scale_y_sqrt()
  # transformed each class count BEFORE stacking, so the bar top equalled
  # sum(sqrt(n_i)) and reading it back gave (sum sqrt(n_i))^2 - neither the
  # window total nor a comparable height between windows. On a linear axis the
  # bar top is exactly the number of records in that window (45-1,808 here).
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1900),
                     breaks = c(0, 500, 1000, 1500)) +
  # 1 Mb window slots: the terminal slot of a chromosome can be shorter, so the
  # axis is records per window, not records per Mb.
  #
  # The panel letter and title sit on this ggplot rather than on a
  # plot_annotation(): patchwork drops the annotation of a nested patchwork when
  # the panel is placed inside the assembled figure, which silently removed the
  # letter "A" from the composite. A labs() title is part of the plot and
  # survives nesting.
  labs(x = NULL, y = "Records per window",
       title = "A  TE-SV structural classes along the 19 chromosomes") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE,
                             keyheight = unit(6.2, "pt"),
                             keywidth = unit(7, "pt"))) +
  th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
             axis.line.x = element_blank(),
             axis.title.y = element_text(size = 5.8, margin = margin(r = 3)),
             plot.margin = margin(2, 2, 4, 2, "pt"))

# ---- lower: fraction of non-INV records with any TE support, 5-window smooth ----
frac <- d[!candidate_class %in% c("inversion_branch", "unresolved"),
          .(n = sum(n_records), te = sum(n_any_te_support)), by = .(chrom, x)]
setorder(frac, chrom, x)
frac[, frac := fifelse(n > 0, te / n, NA_real_)]
# partial = FALSE: the first and last two windows of a chromosome get NA rather
# than a half-window average. The terminal window is a partial 1 Mb window
# (median 45 % of a full window's records) and its TE fraction is unbiased
# (0.644 vs 0.647 chromosome median), so a smoothed edge value would invent a
# terminal dip that is not in the data.
frac[, frac_s := frollmean(frac, 5, align = "center", na.rm = TRUE,
                           partial = FALSE), by = chrom]
GENOME <- sum(frac$te) / sum(frac$n)

# The 5-window smoother returns NA for the first and last two windows of every
# chromosome. Those rows are dropped here and each chromosome is drawn as its
# own line (group = chrom), so the gap is a real gap and the line is never
# joined across a chromosome boundary - and geom_line has no NA rows to report.
frac_line <- frac[!is.na(frac_s)]

pA2 <- ggplot(frac, aes(x = x)) +
  geom_hline(yintercept = GENOME, linewidth = 0.3, linetype = "22",
             colour = "grey30") +
  geom_line(data = frac_line, aes(y = frac_s, group = chrom),
            linewidth = 0.34, colour = "#2C5985") +
  geom_vline(xintercept = chr$off[-1], linewidth = 0.18, colour = "grey80") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, TOT),
                     breaks = chr$mid, labels = sub("PlasH1.Chr", "", chr$chrom)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1),
                     breaks = c(0, 0.5, 1), labels = c("0", "50", "100")) +
  labs(x = "Chromosome (concatenated; 1 Mb window slots)",
       y = "TE support (%)") +
  th + theme(axis.text.x = element_text(size = 5, margin = margin(t = 1)),
             axis.ticks.x = element_blank(),
             axis.title.x = element_text(size = 6, margin = margin(t = 1)),
             axis.title.y = element_text(size = 5.8, margin = margin(r = 3)),
             axis.text.y = element_text(size = 5.4),
             plot.margin = margin(4, 2, 2, 2, "pt"))

# The legend is collected from the upper track and placed under the whole
# panel, so the landscape can use the full 183 mm width instead of losing
# ~30 mm to a right-hand key.
#
# No subtitle: the record accounting (537,203 stacked records; 1,041 INV and 15
# unresolved not stacked) lives in the manuscript caption, not in the artwork.
pA <- (pA1 / pA2) +
  plot_layout(heights = c(1, 0.36), guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.box.margin = margin(1, 0, 0, 0))

save_panel(flush_assembly(pA), "A_landscape", 183, 78)
cat(sprintf("stacked n=%s (INV %s, unresolved %s); TE involvement %.4f (n=%s, te=%s)\n",
            fmt_n(N_STACK), fmt_n(N_INV), fmt_n(N_UNRES), GENOME,
            fmt_n(sum(frac$n)), fmt_n(sum(frac$te))))

# ---- PLOT-001 / PLOT-002 acceptance checks ----
win <- cnt[, .(total = sum(n), k = .N), by = .(chrom, x)]
stopifnot(nrow(win) == TOT)                       # every slot drawn
stopifnot(sum(win$total) == N_STACK)              # bar tops sum to the record count
stopifnot(max(win$total) < 1900)                  # linear y limit covers the data
first <- win[chrom == chr$chrom[1] & x == 0.5]
cat(sprintf("windows drawn=%d (slots=%d); per-window total min=%d max=%d; sum=%s\n",
            nrow(win), TOT, min(win$total), max(win$total), fmt_n(sum(win$total))))
cat(sprintf("windows carrying all five classes: %d/%d; first window %s slot 0 = %d records\n",
            sum(win$k == 5), nrow(win), chr$chrom[1], first$total))
