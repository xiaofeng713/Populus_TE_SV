# B | Observed share against the matched null expectation
#
# Question: is a family frequent because the background is already full of it,
# or because it is genuinely enriched relative to a matched null?
#
# The scatter can only carry models with a finite log ratio. 1,352 models have
# zero observed share and 1 has zero expected share; they are NOT dropped. They
# are drawn in a separate strip that shares the x axis, so the reader sees both
# how many there are and where on the expected-share axis they sit. The single
# zero-expected model cannot sit on a log axis at all, so it is marked at the
# left edge of the strip and named in the caption.
#
# Neither axis is plain genome-wide abundance: obs_share and exp_share come
# from the same fixed stratified sample and the same N_h/n_h weights.

source("common.R")

B <- rd("fig4B_scatter.tsv")
need_cols(B, c("exp_share", "obs_share", "log2_ratio", "reason", "show_in_main",
               "in_matrix", "support_bp", "display_group", "label_top8"))

Bm  <- B[show_in_main == TRUE]
fin <- Bm[is.finite(log2_ratio)]
guard_support(fin$support_bp)
zob <- Bm[reason == "zero_observed"]
zex <- Bm[reason == "zero_expected"]

cat("B: main", nrow(Bm), "| finite", nrow(fin),
    "| zero obs", nrow(zob), "| zero exp", nrow(zex), "\n")

XL  <- c(4e-11, 2e-1)
BRK <- c(1e-10, 1e-8, 1e-6, 1e-4, 1e-2)
BLAB <- c("1e-10", "1e-8", "1e-6", "1e-4", "1e-2")

# Zoomed view of the eight pre-registered points only. The source coordinates
# are unchanged; short labels are staggered in two columns and linked back.
BL <- fin[label_top8 == 1L]
stopifnot(nrow(BL) == 8L)
setorder(BL, model_id)
BL[, `:=`(label = seq_len(.N), zx = log10(exp_share), zy = log10(obs_share))]
fwrite(BL[, .(label, model_id, display_name, exp_share, obs_share, log2_ratio)],
       file.path(OUT, "B_label_key.tsv"), sep = "\t")
ZXL <- c(-5.27, -3.70)
ZYL <- c(-9.08, -7.56)
BL[, zx_lab := fifelse(zx < -4.31, -5.15, -3.82)]
setorder(BL, zx_lab, zy, zx)
BL[, zy_lab := if (zx_lab[1] > -4.31) zy else seq(-8.89, -7.76, length.out = .N),
   by = zx_lab]
BL[, zx_line := zx_lab + fifelse(zx_lab < -4.31, 0.09, -0.09)]
p_zoom <- ggplot(BL, aes(zx, zy)) +
  geom_segment(aes(xend = zx_line, yend = zy_lab), linewidth = 0.21, colour = "grey38") +
  geom_point(aes(fill = display_group, size = support_bp), shape = 21,
             colour = "grey30", stroke = SUPPORT_STROKE) +
  geom_text(aes(x = zx_lab, y = zy_lab, label = label), size = 1.9,
            colour = "black") +
  scale_fill_manual(values = GROUP_COL, guide = "none") +
  support_size() +
  scale_x_continuous(limits = ZXL, breaks = c(-5, -4), labels = c("1e-5", "1e-4"),
                     position = "top", expand = c(0, 0)) +
  scale_y_continuous(limits = ZYL, breaks = c(-9, -8), labels = c("1e-9", "1e-8"),
                     expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + th4 +
  theme(axis.text = element_text(size = 5.3, colour = "black"),
        panel.border = element_rect(fill = NA, linewidth = 0.27, colour = "grey30"),
        axis.line = element_blank(), plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(0.5, 0.5, 0.5, 0.5, "pt"))
zoom_layers <- ggplot_build(p_zoom)$data
stopifnot(identical(zoom_layers[[1]]$x, BL$zx),
          identical(zoom_layers[[1]]$y, BL$zy),
          identical(zoom_layers[[2]]$x, BL$zx),
          identical(zoom_layers[[2]]$y, BL$zy),
          identical(zoom_layers[[3]]$label, BL$label),
          all(is.finite(zoom_layers[[1]]$xend)),
          all(is.finite(zoom_layers[[1]]$yend)))
cat("B inset: 8 rendered numbered anchors match both original shares\n")

INSET <- c(xmin = -10.18, xmax = -5.95, ymin = -4.30, ymax = -0.95)
# Reserve an empty corner, with clearance for the maximum marker radius.
stopifnot(!any(log10(fin$exp_share) < INSET["xmax"] + 0.17 &
               log10(fin$obs_share) > INSET["ymin"] - 0.15))
pB1 <- ggplot(fin, aes(exp_share, obs_share)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22",
              colour = "grey55", linewidth = 0.3) +
  geom_point(aes(fill = display_group, size = support_bp), shape = 21,
             colour = "grey30", stroke = SUPPORT_STROKE, alpha = 0.62) +
  geom_point(data = fin[in_matrix == TRUE], aes(size = support_bp), shape = 21,
             fill = NA, colour = "black", stroke = 0.32) +
  annotate("rect", xmin = 10^ZXL[1], xmax = 10^ZXL[2],
           ymin = 10^ZYL[1], ymax = 10^ZYL[2], fill = NA, colour = "grey30",
           linewidth = 0.30, linetype = "22") +
  annotation_custom(ggplotGrob(p_zoom), xmin = 10^INSET["xmin"], xmax = 10^INSET["xmax"],
                    ymin = 10^INSET["ymin"], ymax = 10^INSET["ymax"]) +
  scale_x_log10(limits = XL, breaks = BRK, labels = BLAB, expand = c(0, 0)) +
  scale_y_log10(limits = XL, breaks = BRK, labels = BLAB, expand = c(0, 0)) +
  scale_fill_manual(values = GROUP_COL, guide = "none") +
  support_size() +
  labs(x = NULL, y = "Observed share") +
  th4 +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        plot.margin = margin(2, 3, 0, 2, "pt"))

# ---- strip: the models the log axes cannot hold -------------------------
setorder(zob, exp_share)
zob[, yj := 1 + (seq_len(.N) %% 3 - 1) * 0.20]

pB2 <- ggplot() +
  geom_point(data = zob, aes(exp_share, yj), shape = 1, size = 0.26,
             colour = "grey35", stroke = 0.2, alpha = 0.45) +
  annotate("point", x = XL[1] * 1.06, y = 1, shape = 4, size = 0.75,
           stroke = 0.5, colour = "black") +
  scale_x_log10(limits = XL, breaks = BRK, labels = BLAB, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.60, 1.40), expand = c(0, 0)) +
  labs(x = "Expected share under the matched null", y = NULL) +
  th4 +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        plot.margin = margin(0, 3, 2, 2, "pt"))

# ---- right: distribution of the finite log ratios -----------------------
med <- median(fin$log2_ratio)
HB <- hist(fin$log2_ratio, breaks = seq(-14, 8, length.out = 45), plot = FALSE)
HD <- data.table(y = HB$mids, n = HB$counts)
BW <- diff(HB$breaks)[1]
HD[, `:=`(ymin = y - BW * 0.46, ymax = y + BW * 0.46)]
pB3 <- ggplot(HD) +
  geom_rect(aes(xmin = 0, xmax = n, ymin = ymin, ymax = ymax),
            fill = "grey72", colour = NA) +
  geom_hline(yintercept = 0, linetype = "22", colour = "grey45", linewidth = 0.3) +
  geom_hline(yintercept = med, linewidth = 0.4, colour = "#A6432B") +
  annotate("text", x = max(HD$n) * 0.97, y = 2.65,
           label = sprintf("median %.2f", med),
           hjust = 1, vjust = 0.5, size = 1.9, colour = "#A6432B") +
  scale_y_continuous(limits = c(-14, 8), breaks = c(-12, -8, -4, 0, 4, 8),
                     expand = c(0, 0)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.04)), breaks = NULL) +
  labs(x = NULL, y = "log2 (obs / exp)") +
  th4 +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_text(size = 5.2),
        axis.title.y = element_text(size = 5.6),
        plot.margin = margin(2, 2, 0, 3, "pt"))

pB <- pB1 + pB3 + pB2 + plot_spacer() +
  plot_layout(design = "AB\nCD", widths = c(1, 0.30), heights = c(1, 0.10))

save_panel(flush_assembly(pB, "B"), "B_abundance", 102, 92)

cat("B ok\n")
