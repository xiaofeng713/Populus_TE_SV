# Read-only display mapping. No new inference or statistics.
AT <- read5("fig5A_TE_metaprofile.tsv")[order(bin_id)]
AS <- read5("fig5A_SV_metaprofile.tsv")
stopifnot(identical(AT$bin_id, 1:150), uniqueN(AT$n_genes_total) == 1L,
          AT$n_genes_total[1] == 31129L, nrow(AS) == 600L,
          uniqueN(AS, by = c("bin_id", "scope")) == 600L,
          setequal(AS$scope, ALLSC), all(AS$exposure_bp == AT$exposure_bp[AS$bin_id]))
setorder(AS, scope, bin_id)
fwrite(AT, file.path(MAP, "A_TE_display_values.tsv"), sep = "\t")
fwrite(AS, file.path(MAP, "A_SV_display_values.tsv"), sep = "\t")
XBR <- c(.5, 30.5, 50.5, 63, 75.5, 88, 100.5, 120.5, 150.5)
XLA <- c("-5 kb", "-2 kb", "TSS", "25%", "50%", "75%", "TES", "+2 kb", "+5 kb")
xs <- function() scale_x_continuous(breaks = XBR, labels = XLA,
                                    limits = c(-1.1, 152.1), expand = c(0, 0))
regions <- function(top) {
  list(annotate("rect", xmin = 50.5, xmax = 100.5, ymin = 0, ymax = top,
                fill = "#F0F0F0", colour = NA),
       geom_vline(xintercept = c(50.5, 100.5), colour = "#BCBCBC", linewidth = .22),
       geom_vline(xintercept = c(30.5, 120.5), colour = "#AAAAAA",
                  linetype = "22", linewidth = .22))
}
Atop <- ggplot(AT) +
  regions(48) +
  geom_line(aes(bin_id, TE_coverage_pct), colour = "#191919", linewidth = .45) +
  annotate("text", x = c(22, 75.5, 130), y = 46,
           label = c("Upstream", "Gene body", "Downstream"),
           size = SIZE, family = "Arial") +
  xs() + scale_y_continuous(limits = c(0, 50), breaks = c(0, 20, 40), expand = c(0, 0)) +
  labs(x = NULL, y = "TE coverage (%)") + th +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(), plot.margin = margin(2, 7, 8, 2, "pt"))
stopifnot(nrow(build(Atop)[[4]]) == 150L,
          all(build(Atop)[[4]]$y == AT$TE_coverage_pct))

make_A <- function(coord = FALSE) {
  scope_set <- if (coord) ALLSC else ALLSC[1:3]
  val <- if (coord) "coordinate_incidence_per_Mb" else "record_endpoint_incidence_per_Mb"
  d <- AS[scope %chin% scope_set]
  d[, shown := get(val)]
  d[, scope := factor(scope, levels = scope_set)]
  P <- ggplot(d) + regions(5000) +
    geom_line(aes(bin_id, shown, colour = scope, linetype = scope, group = scope),
              linewidth = .44) +
    xs() + scale_y_continuous(limits = c(0, 5000), breaks = seq(0, 4000, 1000),
                               labels = label_comma(), expand = c(0, 0)) +
    scale_colour_manual(values = SCCOL, labels = SCLAB) +
    scale_linetype_manual(values = SCLTY, labels = SCLAB) +
    labs(x = "Position along the oriented gene", y = if (coord)
           "Distinct-coordinate\nincidence / Mb" else "SV end incidence / Mb") + th +
    theme(plot.margin = margin(1.7, 7, 2, 2, "pt"),
          legend.position = if (coord) "bottom" else "none",
          legend.key.width = unit(11, "pt"), legend.spacing.x = unit(2, "pt"))
  L <- as.data.table(build(P)[[4]])
  # Each mapped linetype is an independent, fixed input scope.
  for (s in scope_set) {
    stopifnot(nrow(L[linetype == SCLTY[s]]) == 150L,
              all(L[linetype == SCLTY[s], x] == 1:150),
              all(L[linetype == SCLTY[s], y] == d[scope == s, shown]))
  }
  tag((Atop / P) + plot_layout(heights = c(.77, 1)), "A")
}
figA <- make_A()
figAcoord <- make_A(TRUE)
cat("A: 150 TE bins; three main SV profiles x 150; coordinate-deduplicated supplement has four scopes x 150\n")

B <- read5("fig5B_position_composition.tsv")
stopifnot(nrow(B) == 20L, uniqueN(B, by = c("scope", "pos_class")) == 20L,
          all(B[, .(ok = sum(n) == n_total[1] & abs(sum(frac) - 1) < 1e-12), by = scope]$ok),
          B[scope == COMP[1], unique(n_total)] == 348252L,
          B[scope == COMP[2], unique(n_total)] == 188951L)
BP <- B[scope %chin% COMP]
BP[, `:=`(y = match(pos_class, rev(POS)), pct = 100 * frac)]
BP[, yp := y + fifelse(scope == COMP[1], .095, -.095)]
BB <- merge(BP[scope == COMP[1], .(pos_class, pct, yp)],
            BP[scope == COMP[2], .(pos_class, pct2 = pct, yp2 = yp)], by = "pos_class")
figB <- tag(ggplot() +
  geom_vline(xintercept = c(0, 20, 40, 60), colour = "#E3E3E3", linewidth = .23) +
  geom_segment(data = BB, aes(x = pct, xend = pct2, y = yp, yend = yp2),
               linewidth = .48, colour = "#BABABA") +
  geom_point(data = BP, aes(pct, yp, fill = scope, shape = scope), size = 2.1,
             stroke = .32, colour = "#2C2C2C") +
  scale_fill_manual(values = setNames(c("#161616", "#FFFFFF"), COMP), guide = "none") +
  scale_shape_manual(values = setNames(c(21, 23), COMP), guide = "none") +
  scale_x_continuous(limits = c(-1, 63), breaks = c(0, 20, 40, 60), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:5, labels = rev(POSLAB), limits = c(.5, 5.5), expand = c(0, 0)) +
  labs(x = "Share of records (%)", y = NULL) + th +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank()), "B")
bg <- build(figB)
stopifnot(nrow(bg[[2]]) == 5L, nrow(bg[[3]]) == 10L, all(bg[[3]]$x == BP$pct),
          all(bg[[3]]$y == BP$yp))
cat("B: 10 exact within-scope shares, 5 paired connectors, no inferential layers\n")

make_C <- function(name, nstar) {
  C <- read5(name)[q_family == "group40" & level == "group"]
  stopifnot(nrow(C) == 40L, uniqueN(C, by = c("id", "pos_class")) == 40L)
  C[, `:=`(x = match(pos_class, POS), y = match(id, rev(GROUP)))]
  C[, fill := fifelse(is.finite(log2_ratio_raw), DIV(pmin(4, pmax(-4, log2_ratio_raw))),
              fifelse(reason == "zero_observed", "#E5E5E5", "#B3B3B3"))]
  C[, ink := lumink(fill)]
  C[, lab := fifelse(is.finite(log2_ratio_raw), sprintf("%.2f", log2_ratio_raw),
              fifelse(reason == "zero_observed", "o", "-"))]
  C[, stars := fifelse(outside %chin% c("above", "below") & q < .01 & !is.na(q), "**",
                fifelse(outside %chin% c("above", "below") & q < .05 & !is.na(q), "*", ""))]
  P <- ggplot(C) +
    geom_tile(aes(x, y, fill = fill), width = 1, height = 1, colour = "white", linewidth = .32) +
    geom_text(aes(x, y, label = lab, colour = ink), family = "Arial", size = 2.10) +
    geom_text(data = C[stars != ""], aes(x = x + .39, y = y + .26, label = stars, colour = ink),
              family = "Arial", size = SIZE, hjust = 1) +
    scale_fill_identity() + scale_colour_identity() +
    scale_x_continuous(breaks = 1:5, labels = POSLAB, position = "top",
                       limits = c(.5, 5.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = 1:8, labels = rev(GROUP), limits = c(.5, 8.5), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + th +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text = element_text(size = 5.6))
  G <- build(P)
  stopifnot(length(G) == 3L, nrow(G[[1]]) == 40L, identical(G[[1]]$fill, C$fill),
            all(G[[2]]$label == C$lab), nrow(G[[3]]) == nstar,
            all(G[[3]]$label == C[stars != "", stars]))
  tag(P, "C")
}
figC <- make_C("fig5C_position_enrichment.tsv", 33L)
figCs <- make_C("fig5C_position_sensitivity.tsv", 35L)
cat("C: 40 tiles / 33 supplied q stars; sensitivity 40 / 35; no within-tile share layers\n")

DE <- read5("fig5D_TE_range_ECDF.tsv")[scope == "primary_complete27" & metric == "range_pp"]
DM <- read5("fig5D_TE_range_summary.tsv")[scope == "primary_complete27" & metric == "range_pp"]
setorder(DE, value_pp)
stopifnot(nrow(DM) == 1L, DM$n_pangenes == 9458L, unique(DE$n_total) == 9458L,
          sum(DE$n_at_value) == 9458L, tail(DE$ecdf, 1) == 1,
          all(diff(DE$ecdf) >= 0), DM$median_pp == 38.05)
figD <- tag(ggplot(DE) +
  geom_segment(data = DM, aes(x = median_pp, xend = median_pp, y = 0, yend = .5),
               linetype = "22", colour = "#777777", linewidth = .32) +
  geom_step(aes(value_pp, ecdf), colour = "#242424", linewidth = .58, direction = "hv") +
  geom_point(data = DM, aes(x = median_pp, y = .5), shape = 21,
             size = 1.65, stroke = .31, fill = "white", colour = "#242424") +
  geom_text(data = DM, aes(x = median_pp + 4, y = .285,
                          label = sprintf("Median %.2f pp", median_pp)),
            hjust = 0, family = "Arial", size = SIZE) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(.015, .025))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25),
                     labels = label_percent(accuracy = 1), expand = expansion(mult = c(0, .045))) +
  labs(x = "Promoter TE coverage range (percentage points)", y = "Cumulative pangenes") + th,
  "D")
dg <- build(figD)
stopifnot(nrow(dg[[2]]) == nrow(DE), identical(dg[[2]]$x, DE$value_pp),
          identical(dg[[2]]$y, DE$ecdf))
cat("D: ", nrow(DE), " ECDF vertices, n=9458 complete pangenes, source median 38.05 pp\n", sep = "")
