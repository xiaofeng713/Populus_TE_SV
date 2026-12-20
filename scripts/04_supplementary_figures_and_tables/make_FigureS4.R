# Figure S4: Five-reference robustness of SV catalog, length ECDFs, 22-query SV burden,
# and gene SV-count vs reference-private 21-mer dose effect (S_REF1)

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")

cat("=== Generating Figure S4 ===\n")

ref_order <- c("PlasH1", "PtriH1", "PnigH1", "Pdav", "PeupH1")

# --- Panel A: Stacked SV catalog counts across 5 references (common22) + PlasH1 (all26) ---
cat_df <- read_tsv(file.path(REF_DIR, "S_REF1_catalogue.tsv"), show_col_types = FALSE) %>%
  filter(query_panel == "common22" | (reference == "PlasH1" & query_panel == "all")) %>%
  mutate(
    ref_label = ifelse(query_panel == "all", "PlasH1\n(all 26)", reference),
    ref_label = factor(ref_label, levels = c("PlasH1\n(all 26)", ref_order)),
    svtype = factor(svtype, levels = c("INV", "CXSV", "INS", "DEL"))
  )

cat_tot <- cat_df %>%
  group_by(ref_label) %>%
  summarise(tot = sum(n), .groups = "drop")

sv_cols_4 <- c(
  "DEL"  = unname(PAL_SV["DEL"]),
  "INS"  = unname(PAL_SV["INS_all"]),
  "CXSV" = unname(PAL_SV["CXSV"]),
  "INV"  = unname(PAL_SV["INV"])
)

pA <- ggplot(cat_df, aes(x = ref_label, y = n / 1e3, fill = svtype)) +
  geom_col(width = 0.66) +
  geom_text(data = cat_tot, aes(x = ref_label, y = tot / 1e3 + 22, label = comma(tot)),
            inherit.aes = FALSE, size = PT_L4, fontface = "bold", colour = COL_INK) +
  scale_fill_manual(values = sv_cols_4, breaks = c("DEL", "INS", "CXSV", "INV"), name = "SV type") +
  scale_y_continuous(limits = c(0, 610), expand = c(0, 0)) +
  labs(
    tag = "A", title = "SV catalog composition across five reference anchors",
    subtitle = "Common 22 queries across 5 references; PlasH1 (all 26) shown for cohort sensitivity",
    x = NULL, y = "SV records (thousands)"
  ) +
  theme_pub(base_size = 7.0) +
  theme(legend.position = "top", axis.text.x = element_text(size = FONT_L3_STD))

# --- Panel B: Length ECDF across 4 SV types x 5 references (common22) ---
ecdf_df <- read_tsv(file.path(REF_DIR, "S_REF1_length_ECDF.tsv.gz"), show_col_types = FALSE) %>%
  filter(query_panel == "common22", size_bp >= 50) %>%
  mutate(
    reference = factor(reference, levels = ref_order),
    svtype = factor(svtype, levels = c("DEL", "INS", "CXSV", "INV"))
  )

# Downsample smoothly on log10(size_bp) grid per ref x svtype for crisp vector PDF/SVG
ecdf_thin <- ecdf_df %>%
  mutate(log_bin = round(log10(size_bp), 2)) %>%
  group_by(reference, svtype, log_bin) %>%
  summarise(size_bp = max(size_bp), ecdf = max(ecdf), .groups = "drop")

pB <- ggplot(ecdf_thin, aes(x = size_bp, y = ecdf, colour = reference)) +
  geom_line(linewidth = 0.55, alpha = 0.9) +
  facet_wrap(~ svtype, ncol = 2, scales = "free_x") +
  scale_colour_manual(values = PAL_REF[ref_order], name = "Reference") +
  scale_x_log10(
    breaks = c(50, 500, 5000, 50000, 500000),
    labels = c("50 bp", "500 bp", "5 kb", "50 kb", "500 kb")
  ) +
  scale_y_continuous(limits = c(0, 1.02), breaks = c(0, 0.5, 1.0)) +
  labs(
    tag = "B", title = "SV length ECDF concordance across five references",
    subtitle = "Common 22 queries; CXSV measured by replaced reference span",
    x = "SV length (log scale)", y = "Empirical CDF"
  ) +
  theme_pub(base_size = 7.0) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(size = FONT_L4_DENSE, angle = 25, hjust = 1),
    panel.spacing = unit(2, "mm")
  )

# --- Panel C: 22 common queries x 5 references total SV burden heatmap ---
bur_df <- read_tsv(file.path(REF_DIR, "S_REF1_material_burden.tsv"), show_col_types = FALSE) %>%
  filter(query_panel == "common22") %>%
  group_by(reference, unit_id) %>%
  summarise(total_sv = sum(n_carried, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    reference = factor(reference, levels = ref_order),
    unit_id = factor(unit_id, levels = rev(INGROUP_UNITS)),
    code = factor(unname(UNIT_TO_CODE[as.character(unit_id)]),
                  levels = rev(unname(UNIT_TO_CODE[INGROUP_UNITS])))
  )

pC <- ggplot(bur_df, aes(x = reference, y = code, fill = total_sv / 1e3)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1f", total_sv / 1e3),
                colour = ifelse(total_sv / 1e3 >= 82, "white", COL_INK)),
            size = PT_L4) +
  scale_colour_identity() +
  scale_fill_gradientn(
    colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
    name = "Carried SVs\n(thousands)"
  ) +
  labs(
    tag = "C", title = "Per-assembly SV burden across five references",
    subtitle = "Fixed 22 common queries (ordered by tree); missing GT not imputed as 0",
    x = "Reference anchor", y = NULL
  ) +
  theme_pub(base_size = 7.0) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y = element_text(size = FONT_L4_DENSE),
    legend.position = "right",
    legend.key.width = unit(3, "mm")
  )

# --- Panel D: Gene SV count bin vs reference-private 21-mer gene fraction across 5 refs ---
kmer_df <- read_tsv(file.path(REF_DIR, "S_REF1_kmer_sv_gene_bins.tsv"), show_col_types = FALSE) %>%
  filter(gene_scope == "all_numbered_genes", length_quintile == "all") %>%
  mutate(
    reference = factor(reference, levels = ref_order),
    sv_bin_clean = gsub("\u2013", "-", sv_count_bin),
    sv_count_bin = factor(sv_bin_clean, levels = c("0", "1", "2-3", "4-9", "10+"),
                          labels = c("0", "1", "2-3", "4-9", ">=10"))
  )

pD <- ggplot(kmer_df, aes(x = sv_count_bin, y = 100 * frac_genes_any_private,
                          colour = reference, group = reference)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.1) +
  scale_colour_manual(values = PAL_REF[ref_order], name = "Reference") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.1))) +
  labs(
    tag = "D", title = "Monotonic SV-to-private-21-mer dose effect in genes",
    subtitle = "All numbered chromosomes; common 22 queries (not independent)",
    x = "SV records intersecting gene",
    y = "Genes with >=1 reference-private 21-mer (%)"
  ) +
  theme_pub(base_size = 7.0) +
  theme(legend.position = "bottom")

fig_s4 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1.0, 1.15), widths = c(1.0, 1.05))

save_supp_fig(fig_s4, "FigureS4", width_mm = 192, height_mm = 242)
