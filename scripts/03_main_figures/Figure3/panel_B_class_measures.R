# Panel B | the five structural classes under three different base measures
#
# Source: class_totals.tsv. The same 537,203 records are counted three ways:
#   records, analysed sequence bases (sum_seq_bp), TE-supported bases (sum_te_bp).
# They are NOT interchangeable: a class can be a large share of records and a
# small share of bases. Drawing all three side by side makes that explicit.

source(Sys.getenv("FIG3_SCRIPTS",
  "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/03_Figures/Figure3_v003/scripts/common.R"))

d <- read_pkg("class_totals")
d[, class := factor(class, levels = CLASS_ORDER)]
setorder(d, class)

MEAS <- c(records = "n_records", seq_bp = "sum_seq_bp", te_bp = "sum_te_bp")
MEAS_LAB <- c(records = "Records", seq_bp = "Sequence\n(bp)",
              te_bp = "TE support\n(bp)")

long <- rbindlist(lapply(names(MEAS), function(k) {
  data.table(measure = k, class = d$class, value = d[[MEAS[[k]]]])
}))
long[, measure := factor(measure, levels = names(MEAS))]
long[, frac := value / sum(value), by = measure]
long[, tot := sum(value), by = measure]

# label only segments wide enough to hold text
long[, lab := fifelse(frac >= 0.045, sprintf("%.1f", 100 * frac), "")]
# white text only on the dark end of the ramp
long[, lab_col := fifelse(class %in% c("no_qualifying_element",
                                      "te_within_larger_event"), "grey20", "white")]

# W-01 fix (2026-11-09): label positions are now computed explicitly.
# Previously the label layer carried colour inside aes(), so the text was
# regrouped by colour x fill and stacked in a different order from geom_col;
# every number was printed on the neighbouring segment (multi_element_segment
# 34.9 and no_qualifying_element 43.8 appeared swapped). Labels are now placed
# at the true midpoint of their own segment and the colour is passed as a plain
# vector, so no grouping can drift.
setorder(long, measure, class)            # bottom -> top = CLASS_ORDER, as stacked
long[, ymid := cumsum(frac) - frac / 2, by = measure]

pB <- ggplot(long, aes(x = measure, y = frac, fill = class)) +
  geom_col(width = 0.62, position = position_stack(reverse = TRUE),
           colour = "grey70", linewidth = 0.06) +
  geom_text(data = long, aes(x = measure, y = ymid, label = lab),
            colour = long$lab_col, size = 1.85, inherit.aes = FALSE,
            show.legend = FALSE) +
  geom_text(data = long[class == CLASS_ORDER[1]],
            aes(x = measure, y = 1.035, label = sprintf("%s", fmt_n(tot))),
            inherit.aes = FALSE, size = 2.0, colour = "grey20", vjust = 0) +
  scale_fill_manual(values = CLASS_COL[CLASS_ORDER], breaks = CLASS_ORDER,
                    labels = CLASS_LAB_SHORT[CLASS_ORDER], drop = FALSE) +
  scale_x_discrete(labels = MEAS_LAB[names(MEAS)]) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1.10),
                     breaks = c(0, 0.5, 1), labels = c("0", "50", "100")) +
  labs(x = NULL, y = "Share of total (%)",
       title = "B  Class composition depends on the base measure") +
  th + theme(axis.text.x = element_text(size = 5.4, lineheight = 0.9),
             legend.position = "bottom",
             legend.direction = "horizontal",
             legend.text = element_text(size = 5.2),
             legend.key.height = unit(5.6, "pt"),
             legend.key.width = unit(6.5, "pt"),
             legend.spacing.x = unit(2, "pt"),
             legend.spacing.y = unit(0, "pt"),
             plot.margin = margin(2, 3, 1, 2, "pt")) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

save_panel(pB, "B_class_measures", 92, 64)

# numbers for the report
cat("\nclass shares (%):\n")
print(d[, .(class, records = round(100 * n_records / sum(n_records), 2),
            seq_bp = round(100 * sum_seq_bp / sum(sum_seq_bp), 2),
            te_bp = round(100 * sum_te_bp / sum(sum_te_bp), 2))])
