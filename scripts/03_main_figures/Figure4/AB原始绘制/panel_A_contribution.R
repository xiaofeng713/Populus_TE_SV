# A | Contribution concentration and the long tail
#
# Question: how is the contribution distributed, and where does the selected
# set of 40 models sit inside the full census?
#
# Two curves with different denominators share one axis on purpose:
#   solid  = cumulative mutually exclusive support bp  (denominator 953,266,856)
#   dashed = cumulative union of records               (denominator 537,203)
# The record curve therefore stops at 64.8%, not at 100%. That is a property of
# the data, not a plotting error.

source("common.R")

A  <- rd("fig4A_curve.tsv")
SF <- rd("fig4A_superfamily.tsv")
need_cols(A, c("rank", "cum_share_bp", "cum_share_records"))
need_cols(SF, c("superfamily", "n_models", "support_bp", "share_bp"))

A[, rank := as.integer(rank)]
setorder(A, rank)

AL <- rbind(
  data.table(rank = A$rank, series = "Support bp", value = A$cum_share_bp * 100),
  data.table(rank = A$rank, series = "Records",    value = A$cum_share_records * 100)
)
AL[, series := factor(series, levels = c("Support bp", "Records"))]

mk   <- A[rank %in% c(10, 40, 100)]
half <- A[cum_share_bp >= 0.5, min(rank)]
rend <- A[rank == max(rank)]

pA1 <- ggplot(AL, aes(rank, value, linetype = series)) +
  geom_line(linewidth = 0.45, colour = "black") +
  geom_point(data = mk, aes(rank, cum_share_bp * 100), inherit.aes = FALSE,
             size = 0.85, shape = 16) +
  geom_text(data = mk, aes(rank, cum_share_bp * 100,
                           label = sprintf("%.1f", cum_share_bp * 100)),
            inherit.aes = FALSE, size = 1.85, vjust = -0.55, hjust = 1.12) +
  annotate("point", x = half, y = 50, size = 0.8, shape = 1, stroke = 0.4) +
  annotate("text", x = rend$rank, y = rend$cum_share_records * 100,
           label = sprintf("%.1f", rend$cum_share_records * 100),
           size = 1.9, hjust = 1.05, vjust = -0.7) +
  scale_x_log10(breaks = c(1, 10, 40, 100, 1000, nrow(A)),
                labels = c("1", "10", "40", "100", "1,000", fmt_n(nrow(A))),
                limits = c(0.92, nrow(A) * 1.35), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 103), breaks = c(0, 25, 50, 75, 100),
                     labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  scale_linetype_manual(values = c("Support bp" = "solid", "Records" = "22")) +
  labs(x = "TE family model rank (log scale)", y = "Cumulative share") +
  th4 +
  theme(legend.position = "inside", legend.position.inside = c(0.015, 0.97),
        legend.justification.inside = c(0, 1),
        legend.background = element_blank(),
        legend.key.width = unit(9, "pt"),
        legend.key.height = unit(6, "pt"),
        legend.spacing.y = unit(0.5, "pt"))

# right: composition of the selected 40 models, one 100% stacked column.
# geom_rect with explicit ymin/ymax instead of position_stack, so the order is
# fixed by the data rather than by whatever the stacking algorithm decides.
SF[, superfamily := factor(superfamily, levels = GROUP_ORDER)]
setorder(SF, superfamily)
SF[, ymax := cumsum(share_bp) * 100]
SF[, ymin := ymax - share_bp * 100]
SF[, ymid := (ymin + ymax) / 2]
SF[, lab := sprintf("%.1f", share_bp * 100)]
SF[, ink := fifelse(lum(GROUP_COL[as.character(superfamily)]) >= 0.55,
                    "black", "white")]
# The segment shares are printed inside the bar, so the legend carries the
# class names only. Repeating the number in both places wasted half the strip.
LEG_LAB <- setNames(as.character(SF$superfamily), as.character(SF$superfamily))

pA2 <- ggplot(SF) +
  geom_rect(aes(xmin = 0.74, xmax = 1.26, ymin = ymin, ymax = ymax,
                fill = superfamily), colour = NA) +
  geom_text(data = SF[share_bp >= 0.05], aes(x = 1, y = ymid, label = lab),
            size = 1.9, colour = SF[share_bp >= 0.05, ink]) +
  scale_fill_manual(values = GROUP_COL, labels = LEG_LAB) +
  scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100),
                     labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0.55, 1.45), expand = c(0, 0)) +
  labs(y = "Share of Top 40 (%)", x = NULL) +
  th4 +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        legend.position = "none",
        plot.margin = margin(2, 2, 2, 6, "pt"))

pA <- (pA1 | pA2) + plot_layout(widths = c(1, 0.30))

save_panel(flush_assembly(pA, "A"), "A_contribution", 102, 92)

cat("A ok: models", nrow(A), "| 50% at rank", half, "\n")
cat("   Top10", sprintf("%.2f%%", A[rank == 10, cum_share_bp] * 100),
    "Top40", sprintf("%.2f%%", A[rank == 40, cum_share_bp] * 100),
    "Top100", sprintf("%.2f%%", A[rank == 100, cum_share_bp] * 100), "\n")
cat("   record curve end", sprintf("%.2f%%", rend$cum_share_records * 100), "\n")
