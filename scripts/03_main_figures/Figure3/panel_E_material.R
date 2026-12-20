# Panel E | per-material class composition
#
# Source: material_class_long.tsv. 26 materials, one denominator each; the five
# fractions sum to 1 within a material. Row order follows species_order.tsv
# row order (its top_to_bottom column skips the value 5, so the number is not
# used as a rank). A record carried by several materials appears in each of
# them, so these are composition profiles, not independent events.

source(Sys.getenv("FIG3_SCRIPTS",
  "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/03_Figures/Figure3_v003/scripts/common.R"))

sp <- read_species()
d <- read_pkg("material")
need_cols(d, c("sample", "class", "n_records", "denominator", "fraction"),
          "05_材料分层")
need_levels(d$class, CLASS_ORDER, "05_材料分层 class")
d[, `:=`(n_records = as.integer(n_records), denominator = as.integer(denominator),
         fraction = as.numeric(fraction))]
d[, class := factor(class, levels = CLASS_ORDER)]

n0 <- nrow(d)
d <- merge(d, sp[, .(sample, rank)], by = "sample")
need_same_rows(n0, nrow(d), "05_材料分层 x 物种显示顺序")   # no material silently dropped
setorder(d, rank, class)
# top of the panel = first species, so invert the rank for a discrete axis
d[, y := factor(sample, levels = rev(sp$sample))]
d[, den := max(denominator), by = sample]

pE <- ggplot(d, aes(x = fraction, y = y, fill = class)) +
  geom_col(width = 0.74, position = position_stack(reverse = TRUE),
           colour = "grey72", linewidth = 0.05) +
  geom_text(data = d[class == CLASS_ORDER[1]],
            aes(x = 1.012, y = y, label = fmt_n(den)),
            inherit.aes = FALSE, hjust = 0, size = 1.9, colour = "grey25") +
  scale_fill_manual(values = CLASS_COL[CLASS_ORDER], breaks = CLASS_ORDER,
                    labels = CLASS_LAB_SHORT[CLASS_ORDER], drop = FALSE) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 1.14),
                     breaks = c(0, 0.5, 1), labels = c("0", "50", "100")) +
  labs(x = "Share of the material's classified records (%)", y = NULL,
       title = "E  Class composition per material") +
  th + theme(axis.text.y = element_text(size = 5.2, margin = margin(r = 1)),
             axis.text.x = element_text(size = 5.4),
             axis.title.x = element_text(size = 5.8),
             legend.position = "bottom",
             legend.direction = "horizontal",
             legend.text = element_text(size = 5),
             legend.key.height = unit(5.4, "pt"),
             legend.key.width = unit(6.2, "pt"),
             legend.spacing.x = unit(2, "pt"),
             legend.spacing.y = unit(0, "pt"),
             plot.margin = margin(2, 3, 1, 2, "pt")) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

save_panel(pE, "E_material", 92, 92)

cat("\ndenominator range:", range(d$den), " sum:", fmt_n(sum(unique(d[, .(sample, den)])$den)), "\n")
