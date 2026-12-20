# Panel G | three representative deletion sites
#
# Sources:
#   case_metadata.tsv            reference interval, query junction, strand, evidence
#   case_alignment_segments.tsv  aligned M/=/X blocks with query coordinates
#   case_te_support.tsv          mutually exclusive TE support on the reference side
#
# Each case is drawn twice, sharing the reference axis:
#   upper  schematic alignment path (reference vs query). The 3-10 bp CIGAR
#          blocks are far below one pixel at this width, so what is visible is
#          the path through block midpoints: it runs diagonally, then jumps
#          horizontally across the deleted interval while the query continues -
#          that horizontal run IS the deletion. This is NOT a base-level dot plot.
#   lower  the TE support segments coloured by group.
#
# The query axis is drawn in alignment orientation so all three cases read
# left-to-right; case 2 aligns on the minus strand, which is stated in its
# facet label. The TE intervals are mutually exclusive support segments, not
# individual elements, so no element outline is implied and adjacent same-colour
# segments are not merged. No TSD, mechanism or ancestral-polarity annotation is
# added, per the handoff.

source(Sys.getenv("FIG3_SCRIPTS",
  "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/03_Figures/Figure3_v003/scripts/common.R"))

meta <- read_pkg("case_meta")
aln  <- read_pkg("case_aln")
tes  <- read_pkg("case_te")
need_cols(meta, c("case_id", "class", "ref_chrom", "ref_start0", "ref_end0",
                  "query_sample", "strand"), "11_代表位点")
need_cols(aln, c("case_id", "ref_start0", "ref_end0", "query_start_oriented",
                 "query_end_oriented", "strand"), "12_代表位点比对")
need_cols(tes, c("case_id", "ref_start0", "ref_end0", "group"), "13_代表位点TE支持")
need_levels(tes$group, GROUP_ORDER, "13_代表位点TE支持 group")

for (dt in list(meta, aln, tes)) {
  for (cl in c("ref_start0", "ref_end0")) if (cl %in% names(dt))
    dt[, (cl) := as.integer(get(cl))]
}
aln[, `:=`(query_start_oriented = as.integer(query_start_oriented),
           query_end_oriented = as.integer(query_end_oriented))]

meta[, case_id := factor(case_id, levels = paste0("case_", 1:3))]
setorder(meta, case_id)
aln[, case_id := factor(case_id, levels = levels(meta$case_id))]
tes[, case_id := factor(case_id, levels = levels(meta$case_id))]

n_aln <- nrow(aln)
aln <- merge(aln, meta[, .(case_id, del0 = ref_start0, del1 = ref_end0)],
             by = "case_id")
need_same_rows(n_aln, nrow(aln), "12_代表位点比对 x 11_代表位点")
n_tes <- nrow(tes)
tes <- merge(tes, meta[, .(case_id, del0 = ref_start0, del1 = ref_end0)],
             by = "case_id")
need_same_rows(n_tes, nrow(tes), "13_代表位点TE支持 x 11_代表位点")

# reference coordinates in kb relative to the deletion start
aln[, `:=`(rx0 = (ref_start0 - del0) / 1000, rx1 = (ref_end0 - del0) / 1000)]
tes[, `:=`(tx0 = (ref_start0 - del0) / 1000, tx1 = (ref_end0 - del0) / 1000)]

# query coordinate in alignment orientation: increases along the alignment on
# both strands, so every case reads left to right
aln[, qlo := min(pmin(query_start_oriented, query_end_oriented)), by = case_id]
aln[, qhi := max(pmax(query_start_oriented, query_end_oriented)), by = case_id]
aln[, `:=`(qy0 = (query_start_oriented - qlo) / 1000,
           qy1 = (query_end_oriented - qlo) / 1000)]
aln[strand == "-", `:=`(qy0 = (qhi - query_start_oriented) / 1000,
                        qy1 = (qhi - query_end_oriented) / 1000)]
aln[, `:=`(qym = (qy0 + qy1) / 2, rxm = (rx0 + rx1) / 2)]
setorder(aln, case_id, ref_start0)

tes[, group := factor(group, levels = GROUP_ORDER)]

CASE_LAB <- c(
  case_1 = "case 1 | single-element boundary  (+)",
  case_2 = "case 2 | partial-element change  (- strand)",
  case_3 = "case 3 | multi-element segment  (+)")

# x limits per case, shared between the two tracks
rng <- meta[, .(case_id, del0 = ref_start0, del1 = ref_end0)]
rng <- merge(rng, aln[, .(lo = min(rx0), hi = max(rx1)), by = case_id], by = "case_id")
rng <- merge(rng, tes[, .(tlo = min(tx0), thi = max(tx1)), by = case_id], by = "case_id")
rng[, `:=`(xmin = pmin(lo, tlo) - 0.15, xmax = pmax(hi, thi) + 0.15)]

dot_plots <- list(); te_plots <- list()
for (i in seq_len(nrow(rng))) {
  cid <- rng$case_id[i]
  xl <- c(rng$xmin[i], rng$xmax[i])
  dd <- aln[case_id == cid]
  tt <- tes[case_id == cid]
  del_w <- (rng$del1[i] - rng$del0[i]) / 1000

  p1 <- ggplot(dd) +
    annotate("rect", xmin = 0, xmax = del_w, ymin = -Inf, ymax = Inf,
             fill = "grey93", colour = NA) +
    geom_segment(aes(x = rx0, xend = rx1, y = qy0, yend = qy1),
                 linewidth = 0.5, colour = "#2C5985") +
    geom_path(aes(x = rxm, y = qym), linewidth = 0.28, colour = "grey45") +
    scale_x_continuous(limits = xl, expand = c(0, 0)) +
    scale_y_continuous(expand = c(0.04, 0.04)) +
    labs(x = NULL, y = "Query\n(kb, oriented)", title = CASE_LAB[[as.character(cid)]]) +
    th + theme(plot.title = element_text(size = 5.4, face = "plain", hjust = 0),
               axis.text.x = element_blank(), axis.ticks.x = element_blank(),
               axis.line.x = element_blank(),
               axis.title.y = element_text(size = 5.2, lineheight = 0.9),
               axis.text.y = element_text(size = 5),
               plot.margin = margin(2, 2, 0, 2, "pt"))

  p2 <- ggplot(tt) +
    annotate("rect", xmin = 0, xmax = del_w, ymin = -Inf, ymax = Inf,
             fill = "grey93", colour = NA) +
    geom_rect(aes(xmin = tx0, xmax = tx1, ymin = 0.25, ymax = 0.75, fill = group),
              colour = "grey40", linewidth = 0.08) +
    scale_x_continuous(limits = xl, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), breaks = NULL, expand = c(0, 0)) +
    scale_fill_manual(values = TE_COL[GROUP_ORDER], breaks = GROUP_ORDER, drop = FALSE) +
    labs(x = "Reference position (kb, from deletion start)", y = "TE") +
    th + theme(axis.title.y = element_text(size = 5, angle = 0, vjust = 0.5,
                                           margin = margin(r = 3)),
               axis.text.x = element_text(size = 5),
               axis.title.x = element_text(size = 5.4),
               axis.ticks.y = element_blank(),
               plot.margin = margin(0, 2, 2, 2, "pt"))

  dot_plots[[i]] <- p1; te_plots[[i]] <- p2
}

# patchwork does not merge the three per-case fill legends (each sub-plot owns
# its own scale), so the legend is built once and placed as a single grob.
leg_dt <- data.table(x = 1, y = 1,
                     group = factor(GROUP_ORDER, levels = GROUP_ORDER))
pleg <- ggplot(leg_dt, aes(x, y, fill = group)) +
  geom_tile() +
  scale_fill_manual(values = TE_COL[GROUP_ORDER], breaks = GROUP_ORDER, drop = FALSE) +
  theme_void() +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.text = element_text(size = 5), legend.title = element_blank(),
        legend.key.height = unit(5.4, "pt"), legend.key.width = unit(6.5, "pt"),
        legend.spacing.x = unit(2, "pt"))
leg <- cowplot::get_legend(pleg)

# The panel letter and title are a text grob in its own row, not a
# plot_annotation(): patchwork discards the annotation of a nested patchwork
# when the panel is placed inside the assembled figure, which silently removed
# the letter "G" (and "A", fixed the same way in panel_A_landscape.R) from the
# composite. A grob row survives nesting.
ttl <- wrap_elements(full = grid::textGrob(
  "G  Three deletion sites: alignment path and TE support",
  x = grid::unit(1, "pt"), hjust = 0,
  gp = grid::gpar(fontsize = 7.4, fontface = "bold", col = "black")))

# No subtitle: "grey band = deleted interval; upper = alignment path; lower =
# TE support" describes what the two tracks plainly show and belongs in the
# manuscript caption.
pG <- ttl / (
  (wrap_plots(c(dot_plots, te_plots), ncol = 3) +
     plot_layout(heights = c(1, 0.26)) &
     theme(legend.position = "none")) /
    wrap_elements(full = leg) +
    plot_layout(heights = c(1, 0.075))
) +
  plot_layout(heights = c(0.06, 1))

save_panel(flush_assembly(pG), "G_cases", 183, 64)

cat("\ncase summary:\n")
print(meta[, .(case_id, class, ref_chrom, ref_start0, ref_end0, query_sample,
               strand, n_carriers, del_kb = round((ref_end0 - ref_start0) / 1000, 2))])
