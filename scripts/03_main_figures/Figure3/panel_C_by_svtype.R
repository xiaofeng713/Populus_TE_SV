# Panel C | structural-class composition within each SV branch
#
# Source: class_by_sv_type.tsv. DEL, CXSV, INS (pure insertion) and
# INS_replacement are kept apart, as the handoff requires: their class
# distributions differ a lot (single-element 8.2 % vs 4.9 %), so averaging or
# pooling proportions would be wrong. Proportions are recomputed within each
# branch from counts, never averaged across branches.

source(Sys.getenv("FIG3_SCRIPTS",
  "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/03_Figures/Figure3_v003/scripts/common.R"))

d <- read_pkg("class_by_type")
need_cols(d, c("class", "sv_type", "n_records", "sum_seq_bp", "sum_te_bp"),
          "02_按SV类型的结构模式")
d[, `:=`(n_records = as.integer(n_records), sum_seq_bp = as.integer(sum_seq_bp),
         sum_te_bp = as.integer(sum_te_bp))]
need_levels(d$class, CLASS_ORDER, "02_按SV类型的结构模式 class")
need_levels(d$sv_type, SV_ORDER, "02_按SV类型的结构模式 sv_type")
d[, class := factor(class, levels = CLASS_ORDER)]
d[, sv_type := factor(sv_type, levels = SV_ORDER)]

d[, frac := n_records / sum(n_records), by = sv_type]
d[, tot := sum(n_records), by = sv_type]
# mean analysed span per branch: the branches differ ~10x in size, and size is a
# strong driver of how many elements an event crosses, so it is printed on the axis
d[, mean_kb := sum(sum_seq_bp) / sum(n_records) / 1000, by = sv_type]
d[, lab := fifelse(frac >= 0.055, sprintf("%.1f", 100 * frac), "")]

# PLOT-004 fix (2026-11-09): white numerals were unreadable on the two palest
# fills. Dark text is used there, white elsewhere, and - as in panel B - the
# label position is computed explicitly (cumsum over CLASS_ORDER, which is the
# stacking order) instead of being passed through position_stack(). Keeping the
# colour out of aes() stops the text layer from regrouping and drifting onto a
# neighbouring segment, which is what went wrong in B before W-01.
d[, lab_col := fifelse(class %in% c("te_within_larger_event",
                                    "no_qualifying_element"), "grey20", "white")]
setorder(d, sv_type, class)
d[, ymid := cumsum(frac) - frac / 2, by = sv_type]

pC <- ggplot(d, aes(x = sv_type, y = frac, fill = class)) +
  geom_col(width = 0.66, position = position_stack(reverse = TRUE),
           colour = "grey70", linewidth = 0.06) +
  geom_text(data = d, aes(x = sv_type, y = ymid, label = lab),
            colour = d$lab_col, size = 1.9, inherit.aes = FALSE,
            show.legend = FALSE) +
  geom_text(data = d[class == CLASS_ORDER[1]],
            aes(x = sv_type, y = 1.035, label = fmt_n(tot)),
            inherit.aes = FALSE, size = 1.9, colour = "grey20", vjust = 0) +
  scale_fill_manual(values = CLASS_COL[CLASS_ORDER], breaks = CLASS_ORDER,
                    labels = CLASS_LAB_SHORT[CLASS_ORDER], drop = FALSE) +
  scale_x_discrete(labels = {
    lab <- c(DEL = "DEL", CXSV = "CXSV", INS = "INS (pure)",
             INS_replacement = "INS (replacement)")
    kb <- unique(d[, .(sv_type, mean_kb)])
    setNames(sprintf("%s\nmean %.1f kb", lab[as.character(kb$sv_type)], kb$mean_kb),
             as.character(kb$sv_type))
  }) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1.10),
                     breaks = c(0, 0.5, 1), labels = c("0", "50", "100")) +
  # the "span alone raises the multi-element share" reading is not established by
  # this figure and was removed on review (PLOT-004); mean span stays on the axis
  labs(x = NULL, y = "Share of records (%)",
       title = "C  Class composition differs by SV branch") +
  th + theme(axis.text.x = element_text(size = 5.4, lineheight = 0.9),
             legend.position = "bottom",
             legend.direction = "horizontal",
             legend.text = element_text(size = 5),
             legend.key.height = unit(5.4, "pt"),
             legend.key.width = unit(6.2, "pt"),
             legend.spacing.x = unit(2, "pt")) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

save_panel(pC, "C_class_by_svtype", 92, 64)

cat("\nper-branch shares (%):\n")
print(dcast(d, sv_type ~ class, value.var = "frac")[, lapply(.SD, function(x)
  if (is.numeric(x)) round(100 * x, 2) else x)])
