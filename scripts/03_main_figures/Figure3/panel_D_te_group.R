# Panel D | TE-group support and enrichment against the matched background
#
# Left  : te_group_totals.tsv — mutually exclusive TE-supported bases per group.
#         These sum to the TE-supported total (the remaining 289 bp is
#         ambiguous and is not drawn, by user decision). records_with_support is
#         NOT additive: one record can carry several groups, so the bar lengths
#         use bases and the record counts are printed as labels only.
# Right : content_enrichment.tsv — observed / null share per class x group,
#         log2 scaled. The null range is a random-shift interval, not a CI, so
#         it is not drawn as error bars; significance comes from q_two_sided.

source(Sys.getenv("FIG3_SCRIPTS",
  "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/03_Figures/Figure3_v003/scripts/common.R"))

# ---------------- left: support bases ----------------
g <- read_pkg("te_group")
need_cols(g, c("group", "assigned_bp", "records_with_support"), "03_TE类别支持量")
need_levels(g$group, c(GROUP_ORDER, "ambiguous"), "03_TE类别支持量 group")
g[, `:=`(assigned_bp = as.numeric(assigned_bp),
         records_with_support = as.integer(records_with_support))]
g <- g[!group %in% c("ambiguous", "Caulimovirus")]
g[, group := factor(group, levels = rev(GROUP_ORDER))]
TOT_BP <- sum(g$assigned_bp)
# the label is built as a column, not inside aes(): a variable looked up from the
# script environment is not stored in the saved plot object, so compose_figure.R
# would fail with "object 'TOT_BP' not found" when re-rendering the RDS
g[, lab := sprintf("%.1f%%  |  %s rec", 100 * assigned_bp / TOT_BP,
                   fmt_n(records_with_support))]

pD1 <- ggplot(g, aes(x = assigned_bp / 1e6, y = group, fill = group)) +
  geom_col(width = 0.66, colour = "grey60", linewidth = 0.08) +
  # W-02 fix: ASCII separator, the U+00B7 middle dot was rendered as "B7"
  # under this machine's C locale
  geom_text(aes(label = lab), hjust = -0.06, size = 1.75, colour = "grey20") +
  scale_fill_manual(values = TE_COL[as.character(g$group)], guide = "none") +
  scale_x_log10(limits = c(1, 4000), breaks = c(1, 10, 100, 1000),
                labels = c("1", "10", "100", "1,000"),
                expand = expansion(mult = c(0, 0.55))) +
  labs(x = "TE-supported bases (Mb, log scale; % of TE-supported total)", y = NULL,
       title = "D  TE groups: support and enrichment") +
  th + theme(axis.text.y = element_text(size = 5.6, colour = "black"),
             axis.title.x = element_text(size = 5.8),
             plot.title = element_text(size = 7.4, face = "bold", hjust = 0))

# ---------------- right: enrichment heatmap ----------------
e <- read_pkg("content")
e <- e[!group %in% c("ambiguous", "Caulimovirus")]
e[, class := factor(class, levels = rev(CLASS_ORDER))]
e[, group := factor(group, levels = GROUP_ORDER)]
e[, log2_ratio := as.numeric(log2_ratio)]
e[, q := as.numeric(q_p_two_sided)]
e[, star := fifelse(q < 0.01, "**", fifelse(q < 0.05, "*", ""))]
LIM <- 1.6
# Bottom margin of the heatmap, in points. Panel E is a single plot whose x axis
# sits ~13 mm above the cell edge; panel D ends with a heatmap whose tiles stop
# closer to the edge, so without this padding D hangs lower than E and the D|E
# row has visibly different bottom edges. Value measured on the rendered PNGs
# (scripts/_qa_edges.R), not guessed: with the caption block removed from the
# panel, no extra padding is needed any more.
D_BOTTOM_PT <- 0
# clipping is stored as a column: an env variable inside aes() is not kept in the
# saved plot object and would break compose_figure.R when re-rendering
e[, fill_val := pmax(pmin(log2_ratio, LIM), -LIM)]

pD2 <- ggplot(e, aes(x = group, y = class)) +
  geom_tile(aes(fill = fill_val), colour = "white", linewidth = 0.35) +
  geom_text(aes(label = star), size = 2.3, colour = "grey10", vjust = 0.78) +
  # PLOT-003: six cells exceed +/-1.6 and are clipped for contrast. The
  # saturation is stated in the colour-bar title (the figure has no caption
  # block), and the end labels read <= -1.6 / >= 1.6. log2 and q are unchanged.
  # The q key is part of the legend title, not a caption under the panel: a star
  # with no key is unreadable, and the user asked for no free-standing text.
  scale_fill_gradient2(low = "#2D6A8F", mid = "#F7F7F7", high = "#A6432B",
                       midpoint = 0, limits = c(-LIM, LIM),
                       breaks = c(-LIM, 0, LIM),
                       labels = c("<= -1.6", "0", ">= 1.6"),
                       # three short lines: the guide sits at the right edge of a
                       # 92 mm panel and a single long line is clipped by the
                       # device edge
                       name = "log2 (obs / null)\nclipped at +/-1.6\n* q<0.05  ** q<0.01") +
  scale_x_discrete(labels = c(LTR = "LTR", LINE = "LINE", SINE = "SINE",
                              Helitron = "Helitron",
                              `Other DNA transposon` = "Other DNA",
                              `Unclassified TE` = "Unclassified",
                              Caulimovirus = "Caulimo.")) +
  scale_y_discrete(labels = CLASS_LAB_SHORT) +
  labs(x = NULL, y = NULL) +
  th + theme(axis.text.x = element_text(size = 5.2, angle = 40, hjust = 1),
             axis.text.y = element_text(size = 5.2),
             axis.line = element_blank(), axis.ticks = element_blank(),
             legend.position = "right",
             legend.key.width = unit(5, "pt"),
             legend.key.height = unit(9, "pt"),
             legend.title = element_text(size = 5.2, lineheight = 0.9),
             legend.text = element_text(size = 5),
             # baseline alignment with panel E (tuned by pixel scan, see the
             # note under pD below)
             plot.margin = margin(2, 2, D_BOTTOM_PT, 2, "pt"))

# No caption block: the q key moved into the colour-bar legend title above, so
# panel D carries only the panel letter, axis text and legends.
#
# D is two stacked plots while E is one, so the bottom of the heatmap has to be
# pushed up until it sits on the same baseline as E's x axis (see the margin in
# pD2 above); without that the two panels in the D|E row end at different
# heights, which is what the pixel scan in compose_figure.R now checks.
pD <- pD1 / pD2 + plot_layout(heights = c(0.95, 1))

save_panel(flush_assembly(pD), "D_te_group", 92, 92)
cat(sprintf("TE-supported total %.0f bp (+289 ambiguous not drawn); groups sum %.0f\n",
            TOT_BP + 289, TOT_BP))
