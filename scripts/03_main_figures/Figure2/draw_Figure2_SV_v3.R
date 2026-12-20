# Figure 2 | Panagram k-mer landscape + SV catalogue (six panels)
# A Panagram presence / B SV distribution / C catalogue / D load+sharing /
# E inversions / F genes
#
# Revised 2026-11-08 after audit:
#   * A and B use true window bounds (xmin/xmax), not a fixed-width tile centred
#     on the window start; terminal windows are drawn at their real length.
#   * B top track plots the 1,041 inversion positions from D_inversions.tsv,
#     not the 1 Mb windows that happen to contain an inversion.
#   * B density is per Mb, normalised by the actual window length.
#   * C uses the event size measure defined in sv_common.py (CXSV = replaced
#     reference span, not SVLEN).
#   * F uses the full valid-start-position denominator.
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})

ROOT <- Sys.getenv("SVDS_ROOT", "A:/Populus_TE/09_Analysis_Results/SV_DS")
D    <- file.path(ROOT, "02_Source_Data/fig2_26")
P    <- file.path(ROOT, "02_Source_Data/panagram")
OUT  <- file.path(ROOT, "03_Figures")
if (!dir.exists(D)) stop("missing: ", D)
if (!dir.exists(P)) stop("missing: ", P)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

COL   <- c(DEL = "#C0392B", INS = "#E67E22", CXSV = "#7F8C8D", INV = "#2C5985")

th <- theme_classic(base_size = 7, base_family = "sans") +
  theme(
    axis.line         = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks        = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks.length = unit(1.2, "pt"),
    axis.text         = element_text(size = 6, colour = "black"),
    axis.title        = element_text(size = 6.4, colour = "black"),
    strip.background  = element_blank(),
    strip.text        = element_text(size = 6.4, colour = "black"),
    plot.title        = element_text(size = 7.4, face = "bold", hjust = 0,
                                     margin = margin(b = 1)),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 5.8),
    legend.key.size   = unit(7, "pt"),
    plot.margin       = margin(1.5, 2, 1.5, 2, "pt"),
    panel.grid        = element_blank()
  )

# ---------- chromosome coordinates (shared by A, B) ----------
dCw <- fread(file.path(D, "C_windows.tsv"))
chr <- unique(dCw[, .(chrom, chrom_len)])[order(chrom)]
chr[, off := c(0, cumsum(chrom_len)[-length(chrom_len)])]
chr[, mid := (off + chrom_len / 2) / 1e6]
TOT <- sum(chr$chrom_len) / 1e6

# ==================== A  Panagram k-mer presence ====================
TREE_PG <- c("Pnig_hap2", "Pnig_hap1", "Psim", "Plas", "Plas_hap2",
             "Ptri", "Ptri_hap1", "Ptri_hap2", "Pwua", "Ppse", "Psze", "Pyun", "Pkor",
             "Pdel", "Pade", "Pqio", "Prot", "Pdav", "Ptre", "Palb", "Ppyr", "Pili",
             "Ppru", "Peup_hap1", "Peup_hap2", "Peup")

pres <- fread(file.path(P, "presence_1mb.tsv"))
pres <- pres[sample != "Plas_hap1"]
pres[, chrom := sub("Plas#1#", "PlasH1.", chrom)]
pres <- merge(pres, chr[, .(chrom, off, chrom_len)], by = "chrom")
pres[, xmin := (off + win * 1e6) / 1e6]
pres[, xmax := (off + pmin((win + 1) * 1e6, chrom_len)) / 1e6]
LAB26 <- c(Pnig_hap2 = "PnigH2", Pnig_hap1 = "PnigH1", Psim = "Psim", Plas = "Plas",
           Plas_hap2 = "PlasH2", Ptri = "Ptri", Ptri_hap1 = "PtriH1", Ptri_hap2 = "PtriH2",
           Pwua = "Pwua", Ppse = "Ppse", Psze = "Psze", Pyun = "Pyun", Pkor = "Pkor",
           Pdel = "Pdel", Pade = "Pade", Pqio = "Pqio", Prot = "Prot", Pdav = "Pdav",
           Ptre = "Ptre", Palb = "Palb", Ppyr = "Ppyr", Pili = "Pili", Ppru = "Ppru",
           Peup_hap1 = "PeupH1", Peup_hap2 = "PeupH2", Peup = "Peup")
pres[, sample := factor(sample, levels = rev(TREE_PG))]
pres[, z := (frac_present - mean(frac_present)) / sd(frac_present), by = sample]

occ <- fread(file.path(P, "occupancy_1mb.tsv"))
occ[, chrom := sub("Plas#1#", "PlasH1.", chrom)]
occ <- merge(occ, chr[, .(chrom, off, chrom_len)], by = "chrom")
# window midpoint from the real window length (last window can be short)
occ[, wlen := pmin((win + 1) * 1e6, chrom_len) - win * 1e6]
occ[, xmin := (off + win * 1e6) / 1e6]
occ[, xmax := (off + win * 1e6 + wlen) / 1e6]

pA1 <- ggplot(occ) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = mean_samples),
            fill = COL[["INV"]], alpha = 0.22, colour = NA) +
  geom_step(aes(x = xmin, y = mean_samples), direction = "hv",
            colour = COL[["INV"]], linewidth = 0.24) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, TOT)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 27), breaks = c(0, 27),
                     labels = c("0", "27")) +
  labs(x = NULL, y = "Assemblies\n(of 27)",
       title = "A  Panagram k-mer presence along the 19 chromosomes (rows: 26 materials, Fig. 1 order)") +
  th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
             axis.line.x = element_blank(),
             axis.text.y = element_text(size = 4.6, margin = margin(r = 1)),
             axis.title.y = element_text(size = 4.8, margin = margin(r = 1), lineheight = 0.9),
             axis.ticks.y = element_line(linewidth = 0.25),
             axis.line.y = element_line(linewidth = 0.3),
             plot.margin = margin(1.5, 2, 0, 12, "pt"))

pA2 <- ggplot(pres) +
  geom_rect(aes(xmin = xmin, xmax = xmax,
                ymin = as.numeric(sample) - 0.46, ymax = as.numeric(sample) + 0.46,
                fill = z), colour = NA) +
  scale_fill_gradientn(colours = c("#E8EEF4", "#B7CBDD", "#7FA3C4", "#3D6E9E", "#0B2E52"),
                       limits = c(-2, 2), oob = squish,
                       breaks = c(-2, 0, 2), labels = c("-2", "0", "+2"),
                       name = "Row-centred\npresence (z)") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, TOT)) +
  scale_y_continuous(breaks = seq_along(levels(pres$sample)),
                     labels = LAB26[levels(pres$sample)],
                     expand = c(0.012, 0.012)) +
  labs(x = "Chromosome (concatenated, 437 Mb)", y = NULL) +
  th + theme(axis.text.y = element_text(size = 4.5, margin = margin(r = 1.2)),
             axis.ticks.y = element_blank(),
             axis.text.x = element_text(size = 5),
             plot.margin = margin(0, 2, 1.5, 2, "pt"),
             legend.position = "bottom",
             legend.direction = "horizontal",
             legend.key.height = unit(5, "pt"),
             legend.key.width = unit(16, "pt"),
             legend.title = element_text(size = 5.2),
             legend.text = element_text(size = 4.8),
             legend.margin = margin(0, 0, 0, 0))

pA <- pA1 / pA2 + plot_layout(heights = c(0.22, 1))

# ==================== B  SV distribution ====================
dC <- merge(copy(dCw), chr[, .(chrom, off)], by = "chrom")
dC[, xmin := (off + start) / 1e6]
dC[, xmax := (off + end) / 1e6]
dC[, svtype := factor(svtype, levels = c("DEL", "INS", "CXSV", "INV"))]
dCd <- dC[svtype != "INV"]
YMAX <- max(dCd$density_per_mb) * 1.04

pB1 <- ggplot(dCd) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = density_per_mb,
                fill = svtype), colour = NA) +
  geom_vline(xintercept = chr$off[-1] / 1e6, linewidth = 0.16, colour = "grey84") +
  facet_grid(svtype ~ ., switch = "y") +
  geom_label(data = data.table(svtype = factor(c("DEL", "INS", "CXSV"),
                                               levels = c("DEL", "INS", "CXSV")),
                               x = 2, y = YMAX * 0.96,
                               lab = c("DEL", "INS", "CXSV")),
             aes(x = x, y = y, label = lab), inherit.aes = FALSE,
             hjust = 0, vjust = 1, size = 2.0, colour = "black",
             fill = "white", linewidth = 0, label.padding = unit(0.8, "pt")) +
  scale_fill_manual(values = COL) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, TOT)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, YMAX), breaks = c(0, 400)) +
  labs(x = "Chromosome (concatenated, 437 Mb)", y = "SVs per Mb") +
  th + theme(strip.text.y.left = element_blank(),
             strip.text.y.right = element_blank(),
             strip.background.y = element_blank(),
             strip.placement = "outside",
             panel.spacing.y = unit(1.5, "pt"),
             axis.title.y = element_text(size = 5.6, margin = margin(r = 2)),
             axis.text.y = element_text(size = 4.8, margin = margin(r = 1)),
             axis.text.x = element_text(size = 5, margin = margin(t = 1)),
             axis.ticks.x = element_blank(),
             legend.position = "none")

# real inversion positions (1,041 events), not the windows that contain them
dInv <- fread(file.path(D, "D_inversions.tsv"))
dInv <- merge(dInv, chr[, .(chrom, off)], by = "chrom")
dInv[, x := (off + pos) / 1e6]

pB2 <- ggplot(dInv) +
  geom_segment(aes(x = x, xend = x, y = 0, yend = 1), linewidth = 0.14,
               colour = COL[["INV"]], alpha = 0.65) +
  geom_vline(xintercept = chr$off[-1] / 1e6, linewidth = 0.16, colour = "grey84") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, TOT),
                     breaks = chr$mid, labels = sub("PlasH1.Chr", "", chr$chrom)) +
  scale_y_continuous(expand = c(0, 0), breaks = 0.5,
                     labels = sprintf("INV\n(n = %s)", format(nrow(dInv), big.mark = ","))) +
  labs(x = NULL, y = NULL, title = "B  Genome-wide distribution of SVs") +
  th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
             axis.line.x = element_blank(),
             axis.line.y = element_blank(), axis.ticks.y = element_blank(),
             axis.text.y = element_text(size = 5.2, margin = margin(r = 2), lineheight = 0.9),
             plot.margin = margin(2, 3, 0, 2, "pt"))

pB <- pB2 / pB1 + plot_layout(heights = c(0.15, 1))

# ==================== C  catalogue composition and size spectrum ====================
dCat <- fread(file.path(D, "A_type_counts.tsv"))
dCat[, svtype := factor(svtype, levels = rev(c("DEL", "INS", "CXSV", "INV")))]

pC1 <- ggplot(dCat) +
  geom_rect(aes(xmin = 300, xmax = n, ymin = as.numeric(svtype) - 0.3,
                ymax = as.numeric(svtype) + 0.3, fill = svtype), colour = NA) +
  geom_text(aes(x = n * 1.18, y = as.numeric(svtype), label = comma(n)),
            hjust = 0, size = 2.2, colour = "grey25") +
  scale_x_log10(limits = c(300, 2.2e6), breaks = c(1e3, 1e4, 1e5),
                labels = c("1k", "10k", "100k")) +
  scale_y_continuous(breaks = 1:4, labels = levels(dCat$svtype), expand = c(0.12, 0.12)) +
  scale_fill_manual(values = COL) + guides(fill = "none") +
  labs(x = "Number of VCF records (log scale)", y = NULL,
       title = "C  Catalogue composition and event-size spectrum",
       subtitle = sprintf("%s records in 26 materials; DEL/INS >= 50 bp",
                          format(sum(dCat$n), big.mark = ","))) +
  th + theme(axis.text.y = element_text(size = 6.2), axis.ticks.y = element_blank(),
             plot.subtitle = element_text(size = 5.6, colour = "grey30", hjust = 0))

dLen <- fread(file.path(D, "A_length_hist.tsv"))
dLen[, frac := n / sum(n), by = svtype]
dLen[, svtype := factor(svtype, levels = c("DEL", "INS", "CXSV", "INV"))]
denom <- dLen[, .(n = sum(n)), by = svtype]

pC2 <- ggplot(dLen, aes(10^log10_mid, frac, colour = svtype)) +
  geom_vline(xintercept = c(1e3, 1e4, 1e5, 1e6), linewidth = 0.2,
             linetype = "22", colour = "grey80") +
  geom_line(linewidth = 0.5) +
  scale_x_log10(limits = c(50, 6e6), breaks = c(1e2, 1e3, 1e4, 1e5, 1e6),
                labels = c("100 bp", "1 kb", "10 kb", "100 kb", "1 Mb")) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, .10))) +
  scale_colour_manual(values = COL, breaks = c("DEL", "INS", "CXSV", "INV")) +
  annotate("text", x = 2.6e4, y = 0.082,
           label = "CXSV size = replaced\nreference span", size = 1.7,
           colour = "grey40", lineheight = 0.9) +
  labs(x = "Event size (bp)", y = "Share of events per bin") +
  th + theme(legend.position = c(0.855, 0.86), legend.direction = "vertical",
             legend.background = element_blank(), legend.key.height = unit(6.5, "pt"),
             legend.spacing.y = unit(0.5, "pt"))

pC <- pC1 / pC2 + plot_layout(heights = c(0.44, 0.56))

# ==================== D  per-material load and sharing spectrum ====================
dB <- fread(file.path(D, "B_burden.tsv"))
dB[, sample := factor(sample, levels = rev(sample[order(tree_order)]))]
dBm <- melt(dB[, .(sample, DEL, INS, CXSV, INV)], id.vars = "sample",
            variable.name = "svtype", value.name = "n")
dBm[, svtype := factor(svtype, levels = c("DEL", "INS", "CXSV", "INV"))]
setorder(dBm, sample, svtype)
dBm[, xmax := cumsum(n), by = sample]
dBm[, xmin := xmax - n]
pos_ref <- as.numeric(dB[sample %in% c("Plas", "PlasH2"), sample])
y_ref <- mean(pos_ref)

pD1 <- ggplot(dBm[n > 0]) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = as.numeric(sample) - 0.34,
                ymax = as.numeric(sample) + 0.34, fill = svtype), colour = NA) +
  scale_x_continuous(labels = label_number(scale_cut = cut_short_scale()),
                     expand = expansion(mult = c(0, .03))) +
  scale_y_continuous(breaks = seq_along(levels(dBm$sample)),
                     labels = levels(dBm$sample), expand = c(0, 0.45)) +
  scale_fill_manual(values = COL) + guides(fill = "none") +
  annotate("text", x = 6.0e4, y = y_ref, label = "P. lasiocarpa\n(reference species)",
           hjust = 0, size = 1.75, colour = "grey45", lineheight = 0.9) +
  labs(x = "VCF records carried per material", y = NULL,
       title = "D  Per-material load and sharing spectrum") +
  th + theme(axis.text.y = element_text(size = 5.3, margin = margin(r = 1)),
             axis.ticks.y = element_blank())

dS <- fread(file.path(D, "B_spectrum.tsv"))[n_sv > 0]
dS[, svtype := factor(svtype, levels = c("DEL", "INS", "CXSV", "INV"))]

pD2 <- ggplot(dS, aes(n_carriers, n_sv, colour = svtype)) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.5) +
  scale_y_log10(limits = c(1, 1.4e5), breaks = c(1, 10, 100, 1000, 10000, 100000),
                labels = c("1", "10", "100", "1k", "10k", "100k")) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20, 26), expand = c(0.02, 0)) +
  scale_colour_manual(values = COL) + guides(colour = "none") +
  labs(x = "Materials carrying the record (k)", y = "Number of records (log scale)") +
  th

pD <- pD1 | pD2
pD <- pD + plot_layout(widths = c(1.05, 1))

# ==================== E  inversion size and frequency ====================
dD <- fread(file.path(D, "D_inversions.tsv"))
set.seed(1)
dD[, jit := n_carriers + runif(.N, -0.28, 0.28)]
lab3 <- data.table(
  x = c(104934, 149905, 681849), y = c(26, 19, 10),
  lab = c("Chr04 104.9 kb (fixed)", "Chr04 149.9 kb (polymorphic)", "Chr18 681.8 kb"),
  xpos = c(104934 * 0.80, 149905 * 1.18, 681849 * 1.15),
  hj = c(1, 0, 0))
XLIM <- c(1e3, 6.5e6); YLIM <- c(0.15, 27.9)

pE1 <- ggplot(dD, aes(size_bp, jit)) +
  geom_hline(yintercept = c(5, 10), linewidth = 0.2, linetype = "22", colour = "grey85") +
  geom_point(shape = 21, size = 1.2, stroke = 0.2, colour = "white",
             fill = COL[["INV"]], alpha = 0.5) +
  geom_point(data = lab3, aes(x = x, y = y), shape = 21, size = 2.0,
             stroke = 0.4, colour = "#C0392B", fill = "white") +
  geom_text(data = lab3, aes(x = xpos, y = y + 1.4, label = lab, hjust = hj),
            size = 2.0, colour = "#C0392B") +
  annotate("text", x = 1.1e3, y = 24.3,
           label = sprintf("n = %s inversions   max %.2f Mb (Chr07, k = 1)",
                           format(nrow(dD), big.mark = ","), max(dD$size_bp) / 1e6),
           hjust = 0, vjust = 1, size = 2.0, colour = "grey35") +
  scale_x_log10(limits = XLIM, breaks = c(1e3, 1e4, 1e5, 1e6),
                labels = c("1 kb", "10 kb", "100 kb", "1 Mb")) +
  scale_y_continuous(limits = YLIM, breaks = c(1, 5, 10, 15, 20, 26), expand = c(0, 0)) +
  labs(x = "Inverted span (bp)", y = "Materials carrying (k)",
       title = "E  Inversion size and frequency") +
  th

pE <- pE1

# ==================== F  genes overlapped by SVs ====================
dG <- fread(file.path(P, "gene_sv_overlap.tsv"))
dG[, frac_private := as.numeric(frac_private)]
NG <- nrow(dG)

cnt <- data.table(
  svtype = factor(c("CXSV", "DEL", "INS", "INV"), levels = rev(c("CXSV", "DEL", "INS", "INV"))),
  n = c(sum(dG$n_CXSV > 0), sum(dG$n_DEL > 0), sum(dG$n_INS > 0), sum(dG$n_INV > 0)))
cnt[, pct := 100 * n / NG]

pF1 <- ggplot(cnt, aes(n, svtype, fill = svtype)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("%s  (%.1f%%)", comma(n), pct)), hjust = -0.08,
            size = 2.0, colour = "grey25") +
  scale_x_continuous(limits = c(0, 46000), expand = c(0, 0),
                     breaks = c(0, 10000, 20000, 30000), labels = c("0", "10k", "20k", "30k")) +
  scale_fill_manual(values = COL) + guides(fill = "none") +
  labs(x = "Genes overlapped (of 31,129)", y = NULL,
       title = "F  Genes overlapped by SVs") +
  th + theme(axis.text.y = element_text(size = 6.2), axis.ticks.y = element_blank())

dose <- fread(file.path(P, "gene_sv_bins.tsv"))
dose[, bin := factor(bin, levels = c("0", "1", "2-3", "4-9", "10+"))]
dose[, pct := as.numeric(pct_gene_with_private)]
dose[, pooled_pct := as.numeric(pooled_frac_private) * 100]

# Two summaries of the same bins. They are proportional by construction, so an
# overlaid line would simply trace the bar tops; the pooled value is printed
# inside each bar instead.
pF2 <- ggplot(dose, aes(bin)) +
  geom_col(aes(y = pct), width = 0.72, fill = COL[["INV"]], alpha = 0.82) +
  geom_text(aes(y = pct, label = sprintf("%.1f%%", pct)), vjust = -0.5, size = 1.9,
            colour = "grey25") +
  geom_text(aes(y = 3.0, label = sprintf("%.2f", pooled_pct)), size = 1.45,
            colour = "white") +
  annotate("text", x = 0.58, y = 46.6, hjust = 0, size = 1.6, colour = "grey45",
           lineheight = 0.9,
           label = "top: genes (%)\ninside bar: pooled fraction (%)") +
  scale_y_continuous(limits = c(0, 50), expand = c(0, 0),
                     breaks = c(0, 10, 20, 30, 40)) +
  scale_x_discrete(labels = setNames(sprintf("%s\n%s", dose$bin,
                                             format(dose$n_gene, big.mark = ",")), dose$bin)) +
  labs(x = "SVs overlapping the gene  (genes)",
       y = "Genes with private 21-mers (%)") +
  th + theme(axis.text.x = element_text(size = 5.2, lineheight = 0.9),
             axis.title.y = element_text(size = 5.6, margin = margin(r = 1)))

pF <- pF1 | pF2
pF <- pF + plot_layout(widths = c(1, 1))

# ==================== assembly ====================
fig <- wrap_elements(pA) / wrap_elements(pB) /
  (wrap_elements(pC) | wrap_elements(pD)) /
  (wrap_elements(pE) | wrap_elements(pF)) +
  plot_layout(heights = c(0.88, 0.50, 1.0, 0.92))

ggsave(file.path(OUT, "Figure2_SV_v3.png"), fig, width = 183, height = 264,
       units = "mm", dpi = 400, device = ragg::agg_png, bg = "white")
ggsave(file.path(OUT, "Figure2_SV_v3.pdf"), fig, width = 183, height = 264,
       units = "mm", device = cairo_pdf, bg = "white")
cat("saved\n")
