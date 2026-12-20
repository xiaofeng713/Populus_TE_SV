# Build Supplementary Tables S1-S10 (Excel multi-sheet workbook + UTF-8 TSVs)
# Performs automated numerical verification against manuscript headline values.

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")
suppressPackageStartupMessages({
  library(openxlsx)
  library(data.table)
})

cat("=== Building Supplementary Tables S1-S10 ===\n")

# -----------------------------------------------------------------------------
# Table S1: 28 genomes metadata, TE composition, functional regions, window rho
# -----------------------------------------------------------------------------
gs   <- read_tsv(file.path(DATA_DIR, "Figure1/文库与组装输入/genome_summary.tsv"), show_col_types = FALSE)
tm   <- read_tsv(file.path(DATA_DIR, "Figure1/01_tip_metadata.tsv"), show_col_types = FALSE)
rel  <- read_tsv(file.path(DATA_DIR, "Figure1/03_relative_composition.tsv"), show_col_types = FALSE)
reg  <- read_tsv(file.path(DATA_DIR, "Figure1/15_TE_distribution_by_region.tsv"), show_col_types = FALSE)
cor1 <- read_tsv(file.path(DATA_DIR, "Figure1/22_within_assembly_correlations.tsv"), show_col_types = FALSE)
tag  <- read_tsv(file.path(ROOT_A, "00_Project_Info/TE_analysis_genomes.tsv"), show_col_types = FALSE)
tau  <- read_tsv(file.path(ROOT_A, "00_Project_Info/TE_analysis_units.tsv"), show_col_types = FALSE)

# Compute exact Spearman P per assembly from 11,131 windows
win_all <- read_tsv(file.path(DATA_DIR, "Figure1/22_all_window_scatter.tsv"), show_col_types = FALSE)
cor_p <- win_all %>%
  group_by(unit_id) %>%
  summarise(
    Qualified_1Mb_Windows = n(),
    TE_Gene_Spearman_rho = suppressWarnings(cor.test(gene_pct, TE_pct, method = "spearman", exact = FALSE)$estimate[[1]]),
    TE_Gene_Spearman_P   = suppressWarnings(cor.test(gene_pct, TE_pct, method = "spearman", exact = FALSE)$p.value),
    .groups = "drop"
  )

rel_wide <- rel %>%
  select(unit_id, category, pct) %>%
  pivot_wider(names_from = category, values_from = pct) %>%
  rename(
    Gypsy_pct = Gypsy, Copia_pct = Copia, Other_LTR_pct = `Other LTR`,
    LINE_pct = LINE, SINE_pct = SINE, TIR_pct = TIR, Helitron_pct = Helitron,
    Unclassified_pct = Unclassified, Class_Overlap_pct = `Class overlap`
  ) %>%
  select(unit_id, Gypsy_pct, Copia_pct, Other_LTR_pct, LINE_pct, SINE_pct,
         TIR_pct, Helitron_pct, Unclassified_pct, Class_Overlap_pct)

reg_share <- reg %>%
  mutate(col = case_when(
    region == "Intergenic" ~ "TE_Share_Intergenic_pct",
    region == "Promoter (2 kb)" ~ "TE_Share_Promoter2kb_pct",
    grepl("^Intron", region) ~ "TE_Share_Intron_pct",
    region == "Exon" ~ "TE_Share_Exon_pct",
    TRUE ~ region
  )) %>%
  select(unit_id, col, TE_distribution_pct) %>%
  pivot_wider(names_from = col, values_from = TE_distribution_pct)

reg_own <- reg %>%
  mutate(col = case_when(
    region == "Intergenic" ~ "Region_Own_TE_Intergenic_pct",
    region == "Promoter (2 kb)" ~ "Region_Own_TE_Promoter2kb_pct",
    grepl("^Intron", region) ~ "Region_Own_TE_Intron_pct",
    region == "Exon" ~ "Region_Own_TE_Exon_pct",
    TRUE ~ region
  )) %>%
  select(unit_id, col, TE_pct) %>%
  pivot_wider(names_from = col, values_from = TE_pct)

ann_src <- tau %>%
  select(unit_id, dataset, gene_annotation) %>%
  mutate(Annotation_Source = ifelse(dataset == "superpangenome19", "ANNEVO (Super-pangenome 19)",
                             ifelse(dataset == "haplotype9", "Haplotype-resolved 9-genome panel",
                                    "Salix purpurea v5.1 (Outgroup)")))

all_ord <- tm %>%
  arrange(desc(y)) %>%
  mutate(Order_Tree = row_number()) %>%
  select(Order_Tree, unit_id)

Table_S1 <- all_ord %>%
  left_join(tm %>% select(unit_id, assembly_code, scientific_name, species_group, section, haplotype, analysis_role,
                          assembly_bp, acgt_bp, ambiguous_bp, seq_count, known_TE_bp, TE_plus_unclassified_bp),
            by = "unit_id") %>%
  left_join(ann_src %>% select(unit_id, Annotation_Source), by = "unit_id") %>%
  left_join(rel_wide, by = "unit_id") %>%
  left_join(reg_share, by = "unit_id") %>%
  left_join(reg_own, by = "unit_id") %>%
  left_join(cor_p, by = "unit_id") %>%
  mutate(
    Public_Accession = "[To be supplied by authors]",
    TE_plus_Unclassified_pct = 100 * TE_plus_unclassified_bp / acgt_bp
  ) %>%
  select(
    Order_Tree, Unit_ID = unit_id, Assembly_Code = assembly_code,
    Scientific_Name = scientific_name, Species_Group = species_group,
    Section = section, Haplotype = haplotype, Analysis_Role = analysis_role,
    Public_Accession, Annotation_Source,
    Assembly_bp = assembly_bp, Effective_ACGT_bp = acgt_bp, N_Ambiguous_bp = ambiguous_bp,
    Seq_Count = seq_count, Known_TE_bp = known_TE_bp,
    TE_plus_Unclassified_bp = TE_plus_unclassified_bp, TE_plus_Unclassified_pct,
    Gypsy_pct, Copia_pct, Other_LTR_pct, LINE_pct, SINE_pct, TIR_pct, Helitron_pct,
    Unclassified_pct, Class_Overlap_pct,
    TE_Share_Intergenic_pct, TE_Share_Promoter2kb_pct, TE_Share_Intron_pct, TE_Share_Exon_pct,
    Region_Own_TE_Intergenic_pct, Region_Own_TE_Promoter2kb_pct, Region_Own_TE_Intron_pct, Region_Own_TE_Exon_pct,
    Qualified_1Mb_Windows, TE_Gene_Spearman_rho, TE_Gene_Spearman_P
  )

# Assertions S1
stopifnot(nrow(Table_S1) == 28L)
ing1 <- Table_S1 %>% filter(Analysis_Role == "INGROUP")
stopifnot(nrow(ing1) == 27L,
          abs(min(ing1$TE_plus_Unclassified_pct) - 38.88) < 0.02,
          abs(max(ing1$TE_plus_Unclassified_pct) - 57.37) < 0.02,
          sum(ing1$Qualified_1Mb_Windows) == 11131L)

# -----------------------------------------------------------------------------
# Table S2: Software versions & parameters (S2A) + Pan-TE library summary (S2B)
# -----------------------------------------------------------------------------
Table_S2A <- tibble(
  Analysis_Stage = c(
    "Pan-TE library discovery", "Pan-TE library discovery", "Pan-TE library discovery",
    "Pan-TE library homology re-annotation", "Orthology & species tree", "Synteny-constrained orthology",
    "Alignment-free k-mer sharing", "Whole-genome alignment (SV)", "SV genotyping & merging",
    "Local promoter alignment", "Local null & covariate matching",
    "Diploid RNA-seq quantification", "Cis-regulatory motif scanning",
    "Functional annotation", "Statistical analysis & visualization"
  ),
  Software_Tool = c(
    "EDTA (LTR_retriever / TIR-Learner / HelitronScanner)", "RepeatModeler2", "CD-HIT / 80-80-80 clustering",
    "RepeatMasker", "OrthoFinder (DendroBLAST)", "GENESPACE",
    "Panagram", "minimap2", "SVGAP",
    "minimap2", "Custom Python / R scripts",
    "Salmon", "FIMO (MEME Suite / FIMO-MT)",
    "eggNOG-mapper", "R (ggplot2, patchwork, dplyr, openxlsx)"
  ),
  Version = c(
    "EDTA v2.x [verify exact build]", "[verify exact build]", "[verify exact build]",
    "RepeatMasker v4.x [verify exact build]", "OrthoFinder v2.5.x [verify exact build]", "GENESPACE [verify exact build]",
    "Panagram (k = 21)", "2.28 (project SV); 2.30-r1287 (local promoter)", "SVGAP (project pipeline)",
    "2.30-r1287", "Project frozen scripts (v001-v009)",
    "Salmon 2.8.0 (Windows native) / 1.10.3", "FIMO-MT 5.5.9 (PlantTFDB PWMs)",
    "eggNOG-mapper v3.0.0-beta6", as.character(getRversion())
  ),
  Key_Parameters_and_Thresholds = c(
    "De novo discovery across representative Populus assemblies; Salix purpurea annotated independently with native EDTA",
    "De novo repeat family modeling; plant non-transposase protein domains filtered",
    "80-80-80 rule clustering yielding 9,061 consensus models (panTE_candidate_v1.fa)",
    "Unified library re-annotation across all 27 Populus assemblies; simple/low-complexity/RNA repeats excluded from TE totals",
    "Single-copy orthogroups; DendroBLAST distance matrix; rooted with OUT_Spur",
    "Synteny-constrained 9,461 core 1:1:...:1 single-copy orthogroups",
    "k = 21 canonical k-mers (reverse-complement invariant); 100 bp sampling step (4,367,114 positions on PlasH1)",
    "Whole-genome assembly-to-reference alignment against 5 anchors (PlasH1 primary + PtriH1, Pdav, PeupH1, PnigH1)",
    "DEL/INS >= 50 bp; CXSV replaced reference span; INV orientation reversal; 26 queries on PlasH1 / 22 common queries across 5 refs",
    "Ortholog-constrained pairwise alignment of 2 kb upstream promoters (231 local pairs + 120 WGA pairs = 351 pairs)",
    "Same-chromosome +/-1 Mb local shift (1,000 or 10,000 rounds); DEL edge 4-tier matching (length + flank TE + flank 31-mer + content class); LOO-chr jackknife 95% CI; BH FDR",
    "Competitive diploid reference (HR9_Ptri_H1 + H2, 61,516 transcripts); 27 developing xylem libraries (PRJEB19784); >=20 total reads & >=2/3 TPM in 3/3 replicates",
    "P <= 1e-4 across 255,447 2 kb promoters (9,461 core genes x 27 units); MP00274 (MYB70/AT2G23290) P = 1.12e-5",
    "Shared orthogroup / sequence-identity projection across all 28 units",
    "Vivid-A official palette (TE_SV_palette.tsv); Arial typography; PDF/SVG/300-dpi PNG"
  ),
  Input_and_Output_Scope = c(
    "27 Populus units -> representative discovery libraries", "Populus assemblies -> de novo families", "Raw models -> 9,061 pan-TE consensus models",
    "27 Populus units -> exclusive non-overlapping TE intervals", "28 representative proteomes -> species tree & distances", "27 Populus units -> 9,461 core orthogroups",
    "27 Populus assemblies -> 21-mer presence bitmap & gene private 21-mers", "26 queries vs PlasH1 + 5-ref cross-validation -> PAF", "PAF -> 538,259 PlasH1 SVs; 356,623-526,452 5-ref SVs",
    "351 pairs x 9,461 2 kb promoters -> identity & paired coverage", "537,203 non-INV SVs; 195,847 non-SE DELs; 31,129 genes",
    "PRJEB19784 (ERR1864465-ERR1864491) -> 66 candidate pairs & pg8609", "27 units pg8609 promoters & global TFBS summary",
    "28 units proteomes -> PFAM / GO / KEGG / Preferred_name", "All 11 Supplementary Figures & 10 Supplementary Tables"
  ),
  Script_or_Reference_Path = c(
    "A:/Populus_TE/03_TE/Discovery_libraries", "A:/Populus_TE/03_TE/Library", "A:/Populus_TE/03_TE/Library/panTE_candidate_v1.fa",
    "A:/Populus_TE/03_TE/Annotations", "A:/Populus_TE/05_Orthology", "A:/Populus_TE/05_Orthology",
    "A:/Populus_TE/07_Panagram", "A:/Populus_TE/11_Tools/Alignment/minimap2.exe", "A:/Populus_TE/04_SV",
    "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/Codex_v008_Fig5_Promoter_Divergence", "A:/Populus_TE/09_Analysis_Results/TE_SV_Exploratory_Pilot/DEL_TE_Boundary_v001",
    "G:/Pan_genome-meta-transcript/Pop_TE_EXP/19_ASE_local", "G:/Pan_genome-meta-transcript/Pop_TE_EXP/10_FIMO",
    "A:/Populus_TE/06_Functional_Annotation/by_unit", "A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本"
  )
)

# S2B: Pan-TE library summary (exact counts from panTE_candidate_v1.fa, model_metadata.tsv, model_coverage.tsv, and fig4A_curve.tsv)
mm <- read_tsv(file.path(DATA_DIR, "Figure1/文库与组装输入/model_metadata.tsv"), show_col_types = FALSE) %>%
  filter(library == "Populus")
mc <- read_tsv(file.path(DATA_DIR, "Figure1/文库与组装输入/model_coverage.tsv"), show_col_types = FALSE) %>%
  filter(library == "Populus", bp > 0)
f4_sc <- read_tsv(file.path(DATA_DIR, "Figure4/fig4B_scatter.tsv"), show_col_types = FALSE)
f4a_all <- read_tsv(file.path(DATA_DIR, "Figure4/fig4A_curve.tsv"), show_col_types = FALSE)

fa_path <- file.path(ROOT_A, "03_TE/Library/panTE_candidate_v1.fa")
comp_len_df <- tibble(component_id = character(), seq_len = integer())
if (file.exists(fa_path)) {
  fa_lines <- readLines(fa_path, warn = FALSE)
  hdr_idx <- which(startsWith(fa_lines, ">"))
  hdr_names <- sub("^>([^ \t#]+).*", "\\1", fa_lines[hdr_idx])
  ends <- c(hdr_idx[-1] - 1L, length(fa_lines))
  lens <- vapply(seq_along(hdr_idx), function(i) {
    if (ends[i] <= hdr_idx[i]) return(0L)
    sum(nchar(fa_lines[(hdr_idx[i] + 1L):ends[i]]))
  }, integer(1))
  comp_len_df <- tibble(component_id = hdr_names, seq_len = lens)
}

mm_len <- mm %>%
  mutate(comp_list = strsplit(components, ";|,")) %>%
  unnest(comp_list) %>%
  mutate(comp_list = trimws(comp_list)) %>%
  left_join(comp_len_df, by = c("comp_list" = "component_id")) %>%
  group_by(model_id, category, component_count) %>%
  summarise(consensus_bp = if (all(is.na(seq_len))) NA_real_ else sum(seq_len, na.rm = TRUE), .groups = "drop")

genomic_models <- unique(mc$model_id)
sv_models <- unique(f4a_all$model_id)

Table_S2B <- mm_len %>%
  mutate(
    has_genomic = model_id %in% genomic_models,
    has_sv      = model_id %in% sv_models
  ) %>%
  group_by(TE_Class = category) %>%
  summarise(
    Grouped_Family_Models       = n(),
    Library_Components          = sum(component_count),
    Models_with_Genomic_Support = sum(has_genomic),
    Models_with_SV_Support      = sum(has_sv),
    Median_Consensus_bp         = median(consensus_bp, na.rm = TRUE),
    Q25_Consensus_bp            = quantile(consensus_bp, 0.25, na.rm = TRUE),
    Q75_Consensus_bp            = quantile(consensus_bp, 0.75, na.rm = TRUE),
    Max_Consensus_bp            = max(consensus_bp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(Grouped_Family_Models))

s2b_tot <- tibble(
  TE_Class = "Total (Populus merged models; raw FASTA = 9,061 consensus entries; SV-supported = 6,351 in Fig4A)",
  Grouped_Family_Models = sum(Table_S2B$Grouped_Family_Models),
  Library_Components = sum(Table_S2B$Library_Components),
  Models_with_Genomic_Support = sum(Table_S2B$Models_with_Genomic_Support),
  Models_with_SV_Support = nrow(f4a_all),
  Median_Consensus_bp = median(mm_len$consensus_bp, na.rm = TRUE),
  Q25_Consensus_bp = quantile(mm_len$consensus_bp, 0.25, na.rm = TRUE),
  Q75_Consensus_bp = quantile(mm_len$consensus_bp, 0.75, na.rm = TRUE),
  Max_Consensus_bp = max(mm_len$consensus_bp, na.rm = TRUE)
)
Table_S2B <- bind_rows(Table_S2B, s2b_tot)
cat("  Table S2B totals:", s2b_tot$Grouped_Family_Models, "grouped /", s2b_tot$Models_with_Genomic_Support, "genomic /", s2b_tot$Models_with_SV_Support, "SV (Fig4A)\n")

# -----------------------------------------------------------------------------
# Table S3: Top 12 species-balanced models (S3A), Top 40 x 4 (S3B), 16 x 26 (S3C)
# -----------------------------------------------------------------------------
top12_raw <- read_tsv(file.path(DATA_DIR, "Figure1/05_top12_model_heatmap.tsv"), show_col_types = FALSE)
fnames    <- read_tsv(file.path(DATA_DIR, "Figure4/model_names.tsv"), show_col_types = FALSE)
top12_meta <- top12_raw %>%
  left_join(tip_meta %>% select(unit_id, species_group), by = "unit_id") %>%
  group_by(model_id, superfamily, species_group) %>%
  summarise(sp_mean = mean(value), .groups = "drop") %>%
  group_by(model_id, superfamily) %>%
  summarise(Species_Balanced_Mean_bp_per_Mb = mean(sp_mean), .groups = "drop") %>%
  arrange(desc(Species_Balanced_Mean_bp_per_Mb)) %>%
  mutate(Rank = row_number()) %>%
  left_join(fnames %>% select(model_id, display_name), by = "model_id") %>%
  left_join(mm_len %>% select(model_id, consensus_bp), by = "model_id")

top12_wide <- top12_raw %>%
  mutate(unit_id = factor(unit_id, levels = INGROUP_UNITS)) %>%
  arrange(unit_id) %>%
  select(model_id, unit_id, value) %>%
  pivot_wider(names_from = unit_id, values_from = value)

Table_S3A <- top12_meta %>%
  left_join(top12_wide, by = "model_id") %>%
  select(Rank, Model_ID = model_id, Display_Name = display_name, Superfamily = superfamily,
         Consensus_bp = consensus_bp, Species_Balanced_Mean_bp_per_Mb, all_of(INGROUP_UNITS))

f4c <- read_tsv(file.path(DATA_DIR, "Figure4/fig4C_matrix.tsv"), show_col_types = FALSE)
f4a <- read_tsv(file.path(DATA_DIR, "Figure4/fig4A_curve.tsv"), show_col_types = FALSE)
Table_S3B <- f4c %>%
  left_join(f4a %>% select(model_id, SV_Rank = rank), by = "model_id") %>%
  left_join(mm_len %>% select(model_id, Consensus_bp = consensus_bp), by = "model_id") %>%
  left_join(f4_sc %>% select(model_id, Total_SV_TE_Support_bp = support_bp, Total_SV_Records = n_records), by = "model_id") %>%
  mutate(
    Structure_Mode = recode(structure_class,
      "single_element_boundary" = "SEB",
      "partial_element"         = "PE",
      "multi_element_segment"   = "MES",
      "te_within_larger_event"  = "TWL"
    ),
    Significance_Flag = case_when(
      is.na(q) ~ "NA",
      q < 0.01 ~ "** (q < 0.01)",
      q < 0.05 ~ "* (q < 0.05)",
      TRUE ~ "ns"
    )
  ) %>%
  arrange(SV_Rank, factor(Structure_Mode, levels = c("SEB", "PE", "MES", "TWL"))) %>%
  select(
    SV_Rank, Model_ID = model_id, Display_Name = display_name, TE_Group = display_group,
    Consensus_bp, Total_SV_TE_Support_bp, Total_SV_Records,
    Structure_Mode, Class_Records_Involved = n_records, Class_Support_bp = support_bp,
    Obs_Share_pct = obs_share_raw, Null_Exp_Share_pct = exp_share_raw,
    Raw_log2_OE = log2_ratio_raw, Empirical_P = p, BH_q_160tests = q,
    Outside_95Null = outside, Significance_Flag
  ) %>%
  mutate(Obs_Share_pct = 100 * Obs_Share_pct, Null_Exp_Share_pct = 100 * Null_Exp_Share_pct)

f4e_mat  <- read_tsv(file.path(DATA_DIR, "Figure4/fig4E_matrix.tsv"), show_col_types = FALSE)
f4e_cons <- read_tsv(file.path(DATA_DIR, "Figure4/fig4E_consistency.tsv"), show_col_types = FALSE)
f4e_extra <- f4e_mat %>%
  filter(evaluable == 1) %>%
  group_by(model_id, display_name, display_group, structure_class) %>%
  summarise(
    Zero_Obs_Count = sum(obs_share_raw == 0, na.rm = TRUE),
    Above_95Null_Count = sum(outside == "above", na.rm = TRUE),
    Below_95Null_Count = sum(outside == "below", na.rm = TRUE),
    .groups = "drop"
  )
Table_S3C <- f4e_cons %>%
  left_join(f4e_extra, by = c("model_id", "structure_class")) %>%
  mutate(
    Structure_Mode = recode(structure_class,
      "single_element_boundary" = "SEB",
      "partial_element"         = "PE",
      "multi_element_segment"   = "MES",
      "te_within_larger_event"  = "TWL"
    ),
    Opposite_Dir_Count = case_when(
      direction == "above" ~ Below_95Null_Count,
      direction == "below" ~ Above_95Null_Count,
      TRUE ~ NA_integer_
    )
  ) %>%
  select(
    Model_ID = model_id, Display_Name = display_name, TE_Group = display_group,
    Structure_Mode, Overall_Direction = direction,
    Same_Dir_Exceed95_Count = n_same_side, Total_Eval_Assemblies = n_eval_units,
    Opposite_Dir_Count, Zero_Obs_Count, Consistency_Fraction = consistency_fraction_raw
  )
stopifnot(nrow(Table_S3B) == 160L, nrow(Table_S3C) == 64L)

# -----------------------------------------------------------------------------
# Table S4: PlasH1 538,259 SV summary (S4A), 26 query burden (S4B), 1,041 INV (S4C)
# -----------------------------------------------------------------------------
f2_cnt  <- read_tsv(file.path(DATA_DIR, "Figure2/fig2_26/A_type_counts.tsv"), show_col_types = FALSE)
f2_bur  <- read_tsv(file.path(DATA_DIR, "Figure2/fig2_26/B_burden.tsv"), show_col_types = FALSE)
f2_spec <- read_tsv(file.path(DATA_DIR, "Figure2/fig2_26/B_spectrum.tsv"), show_col_types = FALSE)
f2_inv  <- read_tsv(file.path(DATA_DIR, "Figure2/fig2_26/D_inversions.tsv"), show_col_types = FALSE)
f2_gsv  <- read_tsv(file.path(DATA_DIR, "Figure2/panagram/gene_sv_overlap.tsv"), show_col_types = FALSE)
f2_pres <- read_tsv(file.path(DATA_DIR, "Figure2/panagram/presence_1mb.tsv"), show_col_types = FALSE)

genes_by_sv <- tibble(
  svtype = c("DEL", "INS", "CXSV", "INV"),
  Genes_Overlapped = c(sum(f2_gsv$n_DEL > 0), sum(f2_gsv$n_INS > 0), sum(f2_gsv$n_CXSV > 0), sum(f2_gsv$n_INV > 0))
)
sing_cnt <- f2_spec %>% filter(n_carriers == 1) %>% select(svtype, Singleton_k1_Count = n_sv)

Table_S4A <- f2_cnt %>%
  left_join(sing_cnt, by = "svtype") %>%
  left_join(genes_by_sv, by = "svtype") %>%
  mutate(Proportion_pct = 100 * n / sum(n)) %>%
  select(
    SV_Type = svtype, Total_Records = n, Proportion_pct,
    Median_Length_bp = median_size, IQR_Q25_bp = q1_size, IQR_Q75_bp = q3_size, Max_Length_bp = max_size,
    Singleton_k1_Count, Singleton_k1_pct = pct_private,
    Shared_k_ge5_pct = pct_ge5, Shared_k_ge10_pct = pct_ge10, Genes_Overlapped
  )
stopifnot(sum(Table_S4A$Total_Records) == 538259L)

mean_pres <- f2_pres %>%
  mutate(unit_id = sample_to_unit(sample)) %>%
  group_by(unit_id) %>%
  summarise(Mean_21mer_Presence = mean(frac_present, na.rm = TRUE), .groups = "drop")

Table_S4B <- f2_bur %>%
  left_join(tip_meta %>% select(unit_id, scientific_name, section), by = "unit_id") %>%
  left_join(mean_pres, by = "unit_id") %>%
  arrange(tree_order) %>%
  select(
    Tree_Order = tree_order, Query_Assembly = sample, Unit_ID = unit_id,
    Species = scientific_name, Section = section,
    Total_SV = total, DEL, INS, CXSV, INV, Mean_21mer_Presence
  )

# Compute overlapped genes per inversion directly using interval overlap
inv_dt  <- as.data.table(f2_inv)[, .(INV_ID = sprintf("INV_%04d", .I), chrom, pos, end, size_bp, n_carriers, n_determinable)]
gene_dt <- as.data.table(f2_gsv)[, .(chrom, gstart = start1, gend = end1, gene)]
setkey(gene_dt, chrom, gstart, gend)
inv_ov  <- foverlaps(inv_dt[, .(INV_ID, chrom, start = pos, end = end)], gene_dt,
                     by.x = c("chrom", "start", "end"), by.y = c("chrom", "gstart", "gend"), nomatch = NA)
inv_gcnt <- inv_ov[, .(Overlapped_Genes = sum(!is.na(gene))), by = INV_ID]

Table_S4C <- as_tibble(inv_dt) %>%
  left_join(as_tibble(inv_gcnt), by = "INV_ID") %>%
  mutate(
    Highlighted_in_Text = case_when(
      chrom == "PlasH1.Chr04" & abs(pos - 25013000) < 50000 & size_bp > 100000 ~ "Yes (Chr04 104.9 kb, k=26)",
      chrom == "PlasH1.Chr04" & abs(pos - 15941050) < 10000 & size_bp > 140000 ~ "Yes (Chr04 149.9 kb, k=19)",
      chrom == "PlasH1.Chr18" & size_bp > 650000 & size_bp < 710000 & n_carriers == 10 ~ "Yes (Chr18 681.8 kb, k=10)",
      chrom == "PlasH1.Chr07" & size_bp > 5500000 ~ "Yes (Chr07 5.62 Mb, k=1)",
      TRUE ~ "No"
    )
  ) %>%
  select(INV_ID, Chr = chrom, Start_bp = pos, End_bp = end, Span_bp = size_bp,
         Carriers_k = n_carriers, Callable_Assemblies = n_determinable,
         Overlapped_Genes, Highlighted_in_Text)
stopifnot(nrow(Table_S4C) == 1041L)

# -----------------------------------------------------------------------------
# Table S5: 537,203 non-INV 5-class (S5A), 28 TE tests (S5B), breakpoints + 3 cases (S5C)
# -----------------------------------------------------------------------------
f3_tot  <- read_tsv(file.path(DATA_DIR, "Figure3/original_included/class_totals.tsv"), show_col_types = FALSE)
f3_svt  <- read_tsv(file.path(DATA_DIR, "Figure3/original_included/class_by_sv_type.tsv"), show_col_types = FALSE)
f3_enr  <- read_tsv(file.path(DATA_DIR, "Figure3/display/content_enrichment.tsv"), show_col_types = FALSE)
f3_bps  <- read_tsv(file.path(DATA_DIR, "Figure3/original_included/breakpoint_summary.tsv"), show_col_types = FALSE)
f3_bpt  <- read_tsv(file.path(DATA_DIR, "Figure3/original_included/breakpoint_thresholds.tsv"), show_col_types = FALSE)
f3_bpi  <- read_tsv(file.path(DATA_DIR, "Figure3/original_included/breakpoint_inside.tsv"), show_col_types = FALSE)
f3_case <- read_tsv(file.path(DATA_DIR, "Figure3/original_included/case_metadata.tsv"), show_col_types = FALSE)

f3_svt_pct <- f3_svt %>%
  group_by(sv_type) %>%
  mutate(pct = 100 * n_records / sum(n_records)) %>%
  ungroup() %>%
  select(class, sv_type, pct) %>%
  pivot_wider(names_from = sv_type, values_from = pct)

Table_S5A <- f3_tot %>%
  left_join(f3_svt_pct, by = "class") %>%
  mutate(
    Record_pct = 100 * fraction_records,
    Variant_Seq_pct = 100 * fraction_seq_bp,
    TE_Support_pct = 100 * sum_te_bp / sum(sum_te_bp)
  ) %>%
  select(
    Structure_Class = class, Total_Records = n_records, Record_pct,
    Variant_Seq_bp = sum_seq_bp, Variant_Seq_pct,
    TE_Support_bp = sum_te_bp, TE_Support_pct,
    Any_TE_Support_Records = n_any_te_support,
    DEL_pct = DEL, Pure_INS_pct = INS, INS_Repl_pct = INS_replacement, CXSV_pct = CXSV
  )
stopifnot(sum(Table_S5A$Total_Records) == 537203L,
          abs(Table_S5A$Variant_Seq_pct[Table_S5A$Structure_Class == "multi_element_segment"] - 92.81) < 0.02)

Table_S5B <- f3_enr %>%
  mutate(
    Obs_Share_pct = 100 * obs_share,
    Null_Mean_Share_pct = 100 * null_mean,
    Null_95CI_Low = 100 * null_lower,
    Null_95CI_High = 100 * null_upper
  ) %>%
  select(
    Structure_Class = class, TE_Group = group,
    Obs_Share_pct, Null_Mean_Share_pct, Null_95CI_Low, Null_95CI_High,
    OE_Ratio = ratio, log2_OE = log2_ratio,
    Empirical_P = p_two_sided, BH_q_28tests = q_p_two_sided,
    Sample_N = sample_n, Population_N = population_n
  )
stopifnot(nrow(Table_S5B) == 28L)

bp50 <- f3_bpt %>% filter(window_bp == 1000000, threshold_bp == 50)
Table_S5C <- f3_bps %>%
  filter(window_bp == 1000000) %>%
  left_join(bp50 %>% select(sv_type, Obs_Within_50bp_pct = obs_fraction, Null_Within_50bp_pct = null_fraction,
                            OE_50bp = ratio, BH_q_50bp = q_p_two_sided), by = "sv_type") %>%
  left_join(f3_bpi %>% filter(window_bp == 1000000) %>%
              select(sv_type, Obs_Strict_Inside_pct = obs_strict_interior_fraction,
                     Null_Strict_Inside_pct = null_fraction, OE_Inside = ratio, BH_q_Inside = q_p_two_sided),
            by = "sv_type") %>%
  mutate(
    Null_95CI_Dist = sprintf("%.1f-%.1f", null_median_lower, null_median_upper),
    Obs_Within_50bp_pct = 100 * Obs_Within_50bp_pct,
    Null_Within_50bp_pct = 100 * Null_Within_50bp_pct,
    Obs_Strict_Inside_pct = 100 * Obs_Strict_Inside_pct,
    Null_Strict_Inside_pct = 100 * Null_Strict_Inside_pct
  ) %>%
  select(
    SV_Type = sv_type, Events_N = n_events, Breakpoints_N = n_breakpoints,
    Obs_Median_Dist_bp = obs_median_bp, Null_Mean_Median_Dist_bp = null_median_mean_bp,
    Null_95CI_Dist, Median_Ratio = median_ratio, BH_q_Median = q_p_two_sided,
    Obs_Within_50bp_pct, Null_Within_50bp_pct, OE_50bp, BH_q_50bp,
    Obs_Strict_Inside_pct, Null_Strict_Inside_pct, OE_Inside, BH_q_Inside
  )

Table_S5D_Cases <- f3_case %>%
  select(case_id, class, record_id, ref_chrom, ref_start0, ref_end0, query_sample, query_chrom, strand, mapq, n_carriers, evidence)

# -----------------------------------------------------------------------------
# Table S6: Five-reference robustness (S6A macro invariants + S6B claim matrix)
# -----------------------------------------------------------------------------
sref_str <- read_tsv(file.path(REF_DIR, "S_REF2_structure.tsv"), show_col_types = FALSE)
sref_bp  <- read_tsv(file.path(REF_DIR, "S_REF2_breakpoint.tsv"), show_col_types = FALSE)
sref_cs  <- read_tsv(file.path(REF_DIR, "S_REF3_contribution_summary.tsv"), show_col_types = FALSE)
sref_cm  <- read_tsv(file.path(REF_DIR, "claim_matrix.tsv"), show_col_types = FALSE)

ref_sec_map <- c("PlasH1" = "Leucoides", "PtriH1" = "Tacamahaca", "PnigH1" = "Aigeiros", "Pdav" = "Populus", "PeupH1" = "Turanga")

s6_mes <- sref_str %>%
  filter(sv_analysis_type == "all", candidate_class == "multi_element_segment") %>%
  select(reference, query_panel, Total_NonINV_SV = n_resolved_noninv,
         MES_Record_pct = fraction_assessable_records, MES_Variant_bp_pct = fraction_assessable_allelic_bp,
         MES_te_bp = te_support_bp)

s6_te_tot <- sref_str %>%
  filter(sv_analysis_type == "all", !candidate_class %in% c("inversion_branch", "unresolved")) %>%
  group_by(reference, query_panel) %>%
  summarise(all_te_bp = sum(te_support_bp, na.rm = TRUE), .groups = "drop")

s6_seb <- sref_str %>%
  filter(sv_analysis_type == "all", candidate_class == "single_element_boundary") %>%
  select(reference, query_panel, SEB_Record_pct = fraction_assessable_records)

s6_del50 <- sref_bp %>%
  filter(sv_analysis_type == "DEL", shift_window_bp == 1000000, metric == "within_50bp") %>%
  mutate(DEL_Within50bp_Obs_pct = 100 * obs_share, DEL_Within50bp_Null_pct = 100 * exp_share,
         DEL_Within50bp_OE = obs_share / exp_share) %>%
  select(reference, DEL_Within50bp_Obs_pct, DEL_Within50bp_Null_pct, DEL_Within50bp_OE)

s6_delin <- sref_bp %>%
  filter(sv_analysis_type == "DEL", shift_window_bp == 1000000, metric == "strict_TE_inside_fraction") %>%
  mutate(DEL_Strict_Inside_OE = obs_share / exp_share) %>%
  select(reference, DEL_Strict_Inside_OE)

s6_m50 <- sref_cs %>% filter(metric == "reach_50pct") %>% select(reference, Models_for_50pct_TE_Support = n_models)
s6_t40 <- sref_cs %>% filter(metric == "top40") %>% mutate(Top40_TE_Support_pct = 100 * bp_share) %>% select(reference, Top40_TE_Support_pct)

Table_S6A <- s6_mes %>%
  left_join(s6_te_tot, by = c("reference", "query_panel")) %>%
  left_join(s6_seb, by = c("reference", "query_panel")) %>%
  left_join(s6_del50, by = "reference") %>%
  left_join(s6_delin, by = "reference") %>%
  left_join(s6_m50, by = "reference") %>%
  left_join(s6_t40, by = "reference") %>%
  filter(query_panel == "common22" | (reference == "PlasH1" & query_panel == "all")) %>%
  mutate(
    Section = unname(ref_sec_map[reference]),
    Query_Set = ifelse(query_panel == "common22", "Common22", "All26 (PlasH1 sensitivity)"),
    MES_Record_pct = 100 * MES_Record_pct,
    MES_Variant_bp_pct = 100 * MES_Variant_bp_pct,
    MES_TE_Support_bp_pct = 100 * MES_te_bp / all_te_bp,
    SEB_Record_pct = 100 * SEB_Record_pct,
    # Note: S_REF2_breakpoint & S_REF3_contribution_summary are common22-scoped; mark NA on All26 row to prevent conflation
    DEL_Within50bp_Obs_pct  = ifelse(query_panel == "common22", DEL_Within50bp_Obs_pct, NA_real_),
    DEL_Within50bp_Null_pct = ifelse(query_panel == "common22", DEL_Within50bp_Null_pct, NA_real_),
    DEL_Within50bp_OE       = ifelse(query_panel == "common22", DEL_Within50bp_OE, NA_real_),
    DEL_Strict_Inside_OE    = ifelse(query_panel == "common22", DEL_Strict_Inside_OE, NA_real_),
    Models_for_50pct_TE_Support = ifelse(query_panel == "common22", Models_for_50pct_TE_Support, NA_real_),
    Top40_TE_Support_pct        = ifelse(query_panel == "common22", Top40_TE_Support_pct, NA_real_)
  ) %>%
  arrange(query_panel != "common22", factor(reference, levels = c("PlasH1", "PtriH1", "PnigH1", "Pdav", "PeupH1"))) %>%
  select(
    Reference_Anchor = reference, Section, Query_Set, Total_NonINV_SV,
    MES_Record_pct, MES_Variant_bp_pct, MES_TE_Support_bp_pct, SEB_Record_pct,
    DEL_Within50bp_Obs_pct, DEL_Within50bp_Null_pct, DEL_Within50bp_OE, DEL_Strict_Inside_OE,
    Models_for_50pct_TE_Support, Top40_TE_Support_pct
  )

Table_S6B <- sref_cm %>%
  select(claim_id, main_panel, reference, query_panel, n_assessable, effect_or_direction, result_status, original_definition, limits_and_source)

# Assertions S6
c22 <- Table_S6A %>% filter(Query_Set == "Common22")
stopifnot(nrow(c22) == 5L,
          abs(min(c22$MES_Variant_bp_pct) - 92.36) < 0.05,
          abs(max(c22$MES_Variant_bp_pct) - 94.86) < 0.05,
          abs(min(c22$DEL_Within50bp_OE) - 1.67) < 0.02,
          abs(max(c22$DEL_Within50bp_OE) - 1.77) < 0.02)

# -----------------------------------------------------------------------------
# Table S7: DEL TE-edge 4-tier matching (S7A), 19 chroms (S7B), 4 lengths (S7C), crossing (S7D)
# -----------------------------------------------------------------------------
f5_eff  <- read_tsv(file.path(DATA_DIR, "Figure5/data/effects.tsv"), show_col_types = FALSE)
f5_chr  <- read_tsv(file.path(DATA_DIR, "Figure5/A_chromosome_shares.tsv"), show_col_types = FALSE)
f5_cpro <- read_tsv(file.path(DATA_DIR, "Figure5/D_chromosome_profile.tsv"), show_col_types = FALSE)
f5_len  <- read_tsv(file.path(DATA_DIR, "Figure5/followup_length_recovery/catalog_length.tsv"), show_col_types = FALSE)
f5_xsum <- read_tsv(file.path(DATA_DIR, "Figure5/followup_crossing/summary.tsv"), show_col_types = FALSE)

bin_ord_12 <- c("within_50", "inside_gt500", "inside_101_500", "inside_51_100", "inside_11_50", "inside_1_10",
                "zero", "outside_1_10", "outside_11_50", "outside_51_100", "outside_101_500", "outside_gt500")
Table_S7A <- f5_eff %>%
  filter(class %in% c("all", "other"), model %in% c("local", "joint", "joint_class"), bin %in% bin_ord_12) %>%
  mutate(
    Model_Display = case_when(
      class == "all"   & model == "local"       ~ "All / local",
      class == "all"   & model == "joint"       ~ "All / flank+local",
      class == "all"   & model == "joint_class" ~ "All / joint (flank+content)",
      class == "other" & model == "local"       ~ "Other / local",
      class == "other" & model == "joint"       ~ "Other / flank",
      class == "other" & model == "joint_class" ~ "Other / joint (primary)"
    )
  ) %>%
  arrange(factor(Model_Display, levels = c("All / local", "All / flank+local", "All / joint (flank+content)",
                                           "Other / local", "Other / flank", "Other / joint (primary)")),
          factor(bin, levels = bin_ord_12)) %>%
  select(
    DEL_Subset = class, Null_Model_Key = model, Model_Display, Distance_Bin = bin,
    Census_Records = census_n_records, Sample_Matched = sample_n_matched,
    Weighted_Obs_Endpoints = weighted_observed, Weighted_Exp_Endpoints = weighted_expected,
    Excess_Endpoints = weighted_excess, OE_Ratio = oe,
    Jackknife_95CI_Low = jackkn_lo, Jackknife_95CI_High = jackkn_hi,
    LOO_Min = leave_chr_min, LOO_Max = leave_chr_max
  )

chr_edge <- f5_cpro %>%
  filter(band == "Edge") %>%
  mutate(chrom = sprintf("Plas#1#Chr%02d", chr)) %>%
  select(chrom, OE_0bp_Exact = oe)

Table_S7B <- f5_chr %>%
  mutate(OE_50bp = obs / exp) %>%
  left_join(chr_edge, by = "chrom") %>%
  arrange(chrom) %>%
  select(
    Chromosome = chrom, Weighted_Obs_50bp = obs, Weighted_Exp_50bp = exp,
    Excess_50bp = excess, Excess_Share_pct = share, OE_50bp, OE_0bp_Exact
  )

Table_S7C <- f5_len %>%
  mutate(Excess_Share_pct = 100 * share_excess) %>%
  select(
    Length_Stratum = size_bin, DEL_Records = census_n, Sampled = sampled, Matched = matched,
    Weighted_Obs_50bp = weighted_O, Weighted_Exp_50bp = weighted_E,
    Excess_50bp_Endpoints = excess, Excess_Share_pct, OE_50bp = OE,
    LOO_Min = leave_one_min, LOO_Max = leave_one_max
  )

Table_S7D <- f5_xsum %>%
  mutate(
    Contrast_Type = case_when(
      metric == "single" ~ "Pre-specified primary",
      metric %in% c("multiple", "shortgap_cross", "inside", "outside") ~ "Exploratory decomposition (nominal 95% CI)",
      metric %in% c("any_out_bp", "single_out_bp", "conditional_out_bp") ~ "Outside non-TE excised span (bp)",
      TRUE ~ "Diagnostic covariate balance"
    ),
    Unit = ifelse(metric %in% c("inside", "outside", "shortgap_cross", "single", "multiple"), "Proportion (x100 = %)",
           ifelse(grepl("_bp$", metric), "bp", "Dimensionless"))
  ) %>%
  select(Topology_or_Metric = metric, Contrast_Type, Unit, Observed = observed, Matched_Control = expected,
         Difference = difference, Nominal_95CI_Low = lo, Nominal_95CI_High = hi, LOO_Min = loo_min, LOO_Max = loo_max)

# Assertions S7
oj50 <- Table_S7A %>% filter(DEL_Subset == "other", Null_Model_Key == "joint_class", Distance_Bin == "within_50")
stopifnot(abs(oj50$OE_Ratio - 1.65) < 0.01, abs(oj50$Excess_Endpoints - 30556.6) < 1)

# -----------------------------------------------------------------------------
# Table S8: Gene neighborhood 40 tests (S8A), 351 promoter pairs (S8B), PlasH1 26 attribution (S8C)
# -----------------------------------------------------------------------------
f6_enr  <- read_tsv(file.path(DATA_DIR, "Figure6/ABC/fig5C_position_enrichment.tsv"), show_col_types = FALSE)
f6_dp   <- read_tsv(file.path(DATA_DIR, "Figure6/D/D_pairs.tsv"), show_col_types = FALSE)
f6_ep   <- read_tsv(file.path(DATA_DIR, "Figure6/E/E_Plas26_pairs.tsv"), show_col_types = FALSE)

Table_S8A <- f6_enr %>%
  filter(method == "local_shift_1Mb", level == "group", q_family == "group40") %>%
  mutate(
    Obs_Share_pct = 100 * obs_share_raw,
    Null_Exp_Share_pct = 100 * exp_share_raw,
    Null_95CI_Low = 100 * null_ref_lo_raw,
    Null_95CI_High = 100 * null_ref_hi_raw,
    Exceeds_95Null_and_Sig = (outside %in% c("above", "below")) & !is.na(q) & q < 0.05
  ) %>%
  select(
    TE_Group = display_name, Genomic_Position = pos_class,
    Obs_Share_pct, Null_Exp_Share_pct, Null_95CI_Low, Null_95CI_High,
    log2_OE = log2_ratio_raw, Empirical_P = p, BH_q_40tests = q,
    Outside_95Null = outside, Exceeds_95Null_and_Sig
  )
stopifnot(nrow(Table_S8A) == 40L)

Table_S8B <- f6_dp %>%
  mutate(
    Alignment_Method = ifelse(method == "existing_PAF", "Whole-genome alignment (WGA)", "Local promoter alignment (minimap2)"),
    Median_Identity_pct = 100 * median_identity,
    Median_Paired_Coverage_pct = 100 * median_paired_coverage_evaluable
  ) %>%
  select(
    Pair_ID = pair_id, Assembly_1 = unit_1, Assembly_2 = unit_2,
    Species_1 = species_1, Species_2 = species_2, Same_Species = same_species,
    Same_Material_H1_H2 = same_material_H1_H2, Alignment_Method,
    Phylogenetic_Distance = distance, Evaluable_Ortholog_Promoters = n_evaluable,
    Median_Identity_pct, Median_Paired_Coverage_pct
  )
stopifnot(nrow(Table_S8B) == 351L)

Table_S8C <- f6_ep %>%
  left_join(tip_meta %>% select(unit_id, section), by = c("work_qry" = "unit_id")) %>%
  mutate(
    Subst_TE_SV_Share_pct = 100 * X_te_sv / X,
    Indel_TE_SV_Share_pct = 100 * gap_te_sv / anchored_internal_indel_bp,
    Indel_TE_True_Supported_pct = 100 * gap_te_true_supported / anchored_internal_indel_bp,
    Indel_vs_Subst_TE_SV_Ratio = Indel_TE_SV_Share_pct / Subst_TE_SV_Share_pct
  ) %>%
  arrange(query_tree_order) %>%
  select(
    Pair_ID = pair_id, Query_Assembly = query, Query_Unit = work_qry, Section = section,
    Evaluable_Promoters = n_evaluable, Paired_ACGT_Cols = A,
    Substitution_bp = X, Substitution_per_1kb = substitution_per_1000, Subst_TE_SV_Share_pct,
    Observable_ACGT_bp = window_bp, Anchored_Indel_bp = anchored_internal_indel_bp,
    Anchored_Indel_per_1kb = anchored_indel_per_1000,
    Indel_TE_SV_Share_pct, Indel_TE_True_Supported_pct, Indel_vs_Subst_TE_SV_Ratio
  )
stopifnot(nrow(Table_S8C) == 26L,
          abs(min(Table_S8C$Indel_TE_SV_Share_pct) - 30.28) < 0.05,
          abs(max(Table_S8C$Indel_TE_SV_Share_pct) - 64.66) < 0.05)

# -----------------------------------------------------------------------------
# Table S9: PRJEB19784 27 RNA-seq libraries (S9A) + 66 candidate pairs (S9B)
# -----------------------------------------------------------------------------
f7a <- read_tsv(file.path(DATA_DIR, "Figure7/panel_A_source.tsv"), show_col_types = FALSE)
f7b <- read_tsv(file.path(DATA_DIR, "Figure7/panel_B_source.tsv"), show_col_types = FALSE)
f7e <- read_tsv(file.path(DATA_DIR, "Figure7/panel_E_source.tsv"), show_col_types = FALSE)

f7a_wide <- f7a %>%
  select(group, eligible, H1_screen, H2_screen, cond, hap, pct) %>%
  pivot_wider(names_from = hap, values_from = pct, names_prefix = "pct_")

Table_S9A <- f7e %>%
  left_join(f7a_wide, by = c("group_id" = "group")) %>%
  mutate(
    Stress_Type = case_when(
      group_id == "control" ~ "Control",
      grepl("^cold", group_id) ~ "Cold",
      grepl("^drought", group_id) ~ "Drought",
      grepl("^heat", group_id) ~ "Heat",
      grepl("^salt", group_id) ~ "Salt"
    ),
    Duration = case_when(
      group_id == "control" ~ "Control",
      grepl("short$", group_id) ~ "Short-term",
      grepl("prolonged$", group_id) ~ "Prolonged"
    ),
    Tissue = "Developing xylem"
  ) %>%
  arrange(run_accession) %>%
  select(
    ENA_Run_Accession = run_accession, Condition_Group = group_id, Condition_Label = cond,
    Stress_Type, Duration, Replicate = replicate, Tissue,
    Evaluable_Allele_Pairs = eligible,
    H1_Biased_Pairs = H1_screen, H1_Biased_pct = pct_H1,
    H2_Biased_Pairs = H2_screen, H2_Biased_pct = pct_H2
  )
stopifnot(nrow(Table_S9A) == 27L)

# Join eggNOG functional annotation for all 66 candidate pairs
ann_h1 <- fread(file.path(ROOT_A, "06_Functional_Annotation/by_unit/HR9_Ptri_H1.functional_annotations.tsv"),
                select = c("protein_id", "Preferred_name", "PFAM_domain_names", "KEGG_ko", "GOs", "source_seed_ortholog"))
ann_h2 <- fread(file.path(ROOT_A, "06_Functional_Annotation/by_unit/HR9_Ptri_H2.functional_annotations.tsv"),
                select = c("protein_id", "Preferred_name", "PFAM_domain_names", "KEGG_ko"))

Table_S9B <- f7b %>%
  left_join(as_tibble(ann_h1), by = c("H1" = "protein_id")) %>%
  left_join(as_tibble(ann_h2), by = c("H2" = "protein_id"), suffix = c("_H1", "_H2")) %>%
  mutate(
    Potri_Reference_Gene_ID = ifelse(pg_id == 8609, "Potri.002G162400", NA_character_),
    Functional_Annotation = ifelse(
      pg_id == 8609,
      "GH28 polygalacturonase-like protein (PFAM: Glyco_hydro_28; xylem glycoproteome-detected)",
      paste0(
        ifelse(!is.na(Preferred_name_H1) & Preferred_name_H1 != "-", Preferred_name_H1,
               ifelse(!is.na(Preferred_name_H2) & Preferred_name_H2 != "-", Preferred_name_H2, "Uncharacterized")),
        ifelse(!is.na(PFAM_domain_names_H1) & PFAM_domain_names_H1 != "-", paste0(" [PFAM: ", PFAM_domain_names_H1, "]"), "")
      )
    ),
    Candidate_Direction = ifelse(n_H2 > n_H1, "H2-biased", "H1-biased")
  ) %>%
  arrange(desc(n_H2 + n_H1), desc(min_est_total)) %>%
  select(
    PG_ID = pg_id, H1_Transcript_ID = H1, H2_Transcript_ID = H2,
    Potri_Reference_Gene_ID, Functional_Annotation, KEGG_ko = KEGG_ko_H1,
    Eligible_Conditions = eligible_conditions, n_H1_Biased = n_H1, n_H2_Biased = n_H2,
    Promoter_TE_H1_bp = te1, Promoter_TE_H2_bp = te2,
    Delta_TE_H2_minus_H1_bp = x, Abs_TE_Diff_bp = abs_TE_diff_bp,
    Min_Est_Total_Fragments = min_est_total,
    Control_Median_H1_TPM = median_h1_TPM, Control_Median_H2_TPM = median_h2_TPM,
    Control_log2_H2_H1_Ratio = y, Candidate_Direction
  )
stopifnot(nrow(Table_S9B) == 66L)

# -----------------------------------------------------------------------------
# Table S10: pg8609 27 assemblies (S10A), 27 libraries Salmon TPM (S10B), 6 SNPs (S10C)
# -----------------------------------------------------------------------------
f7c <- read_tsv(file.path(DATA_DIR, "Figure7/panel_C_source.tsv"), show_col_types = FALSE)
f7d <- read_tsv(file.path(DATA_DIR, "Figure7/panel_D_source.tsv"), show_col_types = FALSE)
f7f <- read_tsv(file.path(DATA_DIR, "Figure7/panel_F_source.tsv"), show_col_types = FALSE)

Table_S10A <- f7c %>%
  left_join(tip_meta %>% select(unit_id, scientific_name, section), by = "unit_id") %>%
  left_join(tree_ord %>% rename(Order_Tree = top_to_bottom), by = "unit_id") %>%
  arrange(Order_Tree) %>%
  mutate(
    Motif_Coord_Rel_TSS = ifelse(site == "Hit", paste0(f7d$motif_start[1], "..", f7d$motif_end[1]), NA_character_),
    Motif_Strand = ifelse(site == "Hit", "-", NA_character_),
    Motif_Seq    = ifelse(site == "Hit", f7d$sequence[1], NA_character_),
    FIMO_P       = ifelse(site == "Hit", f7d$FIMO_p[1], NA_real_)
  ) %>%
  select(
    Order_Tree, Unit_ID = unit_id, Assembly_Code = assembly_code,
    Species = scientific_name, Section = section,
    LINE_296bp_Status = frag, Homologous_Site_MP00274_Status = site,
    Motif_Coord_Rel_TSS, Motif_Strand, Motif_Seq, FIMO_P,
    Other_Position_MP00274_Hits = other_position_MP00274_hitcount
  )

# Parse exact Salmon H1 & H2 TPM and NumReads across all 27 quant.sf files on G:
quant_root <- file.path(G_EXP, "19_ASE_local/current_annotation/quant")
pg_h1_tx <- "Ptri#1#Chr02-g685.t1"
pg_h2_tx <- "Ptri#2#Chr02-g690.t1"

s10b_rows <- lapply(Table_S9A$ENA_Run_Accession, function(run_id) {
  qf <- file.path(quant_root, run_id, "quant.sf")
  dt <- fread(qf)
  r1 <- dt[Name == pg_h1_tx]
  r2 <- dt[Name == pg_h2_tx]
  tibble(
    ENA_Run_Accession = run_id,
    Salmon_H1_TPM = r1$TPM[1],
    Salmon_H2_TPM = r2$TPM[1],
    Salmon_H1_NumReads = r1$NumReads[1],
    Salmon_H2_NumReads = r2$NumReads[1]
  )
})
Table_S10B <- bind_rows(s10b_rows) %>%
  left_join(f7e %>% select(run_accession, group_id, replicate, frac), by = c("ENA_Run_Accession" = "run_accession")) %>%
  mutate(
    H2_Share_pct = 100 * Salmon_H2_TPM / (Salmon_H1_TPM + Salmon_H2_TPM),
    Total_Est_Fragments = Salmon_H1_NumReads + Salmon_H2_NumReads
  ) %>%
  arrange(group_id, replicate) %>%
  select(
    ENA_Run_Accession, Condition_Group = group_id, Replicate = replicate,
    Salmon_H1_TPM, Salmon_H2_TPM, H2_Share_pct,
    Salmon_H1_NumReads, Salmon_H2_NumReads, Total_Est_Fragments
  )
stopifnot(nrow(Table_S10B) == 27L,
          max(abs(Table_S10B$H2_Share_pct - f7e$frac[match(Table_S10B$ENA_Run_Accession, f7e$run_accession)])) < 1e-4)

Table_S10C_Summary <- f7f %>%
  mutate(
    Direct_H2_Share_pct = 100 * (1 - H1_fraction),
    Exact_Binom_95CI_Low_pct = 100 * (1 - read_sampling_high),
    Exact_Binom_95CI_High_pct = 100 * (1 - read_sampling_low),
    Salmon_H2_Share_pct = 100 * (1 - Salmon_H1_fraction)
  ) %>%
  select(
    ENA_Run_Accession = run, Replicate = rep,
    H1_Q30_Dedup_Fragments = H1_Q30, H2_Q30_Dedup_Fragments = H2_Q30,
    Conflict_Fragments = conflicts, Direct_H2_Share_pct,
    Exact_Binom_95CI_Low_pct, Exact_Binom_95CI_High_pct,
    Salmon_H1_TPM, Salmon_H2_TPM, Salmon_H2_Share_pct
  )

# Parse 6 symmetric diagnostic SNPs per-site Q30 counts & exact CDS coordinates
c51 <- read_tsv(file.path(G_EXP, "21_ASE_validation/reads/candidate_51mers.tsv"), show_col_types = FALSE) %>%
  filter(pg_id == 8609) %>%
  mutate(allele_base = substr(kmer, marker_offset0 + 1L, marker_offset0 + 1L)) %>%
  select(marker_id, haplotype, CDS_Position_1based = tx_position0, allele_base) %>%
  mutate(CDS_Position_1based = CDS_Position_1based + 1L) %>%
  pivot_wider(names_from = haplotype, values_from = allele_base, names_prefix = "Allele_")

pm_q30 <- read_tsv(file.path(G_EXP, "21_ASE_validation/reads/per_marker_counts_and_exact_CI.tsv"), show_col_types = FALSE) %>%
  filter(pg_id == 8609, quality_set == "snpQ30")

Table_S10C_PerSNP <- pm_q30 %>%
  mutate(
    H2_Fraction_pct = 100 * (1 - H1_fraction),
    H2_95CI_Low_pct = 100 * (1 - H1_95CI_high),
    H2_95CI_High_pct = 100 * (1 - H1_95CI_low)
  ) %>%
  left_join(c51, by = "marker_id") %>%
  arrange(CDS_Position_1based, run) %>%
  select(
    Marker_ID = marker_id, CDS_Position_1based, H1_Allele = Allele_H1, H2_Allele = Allele_H2,
    ENA_Run_Accession = run, H1_Q30_Reads = H1_only, H2_Q30_Reads = H2_only,
    Conflicts = conflicting, Informative_Fragments = informative_fragments,
    H2_Fraction_pct, H2_95CI_Low_pct, H2_95CI_High_pct, Binomial_P = fragment_binomial_p_descriptive
  )
stopifnot(nrow(Table_S10C_PerSNP) == 18L, all(Table_S10C_PerSNP$Conflicts == 0))

# -----------------------------------------------------------------------------
# Write UTF-8 TSVs + Formatted Multi-Sheet Excel Workbook
# -----------------------------------------------------------------------------
sheets_list <- list(
  "Table_S1"           = Table_S1,
  "Table_S2A"          = Table_S2A,
  "Table_S2B"          = Table_S2B,
  "Table_S3A"          = Table_S3A,
  "Table_S3B"          = Table_S3B,
  "Table_S3C"          = Table_S3C,
  "Table_S4A"          = Table_S4A,
  "Table_S4B"          = Table_S4B,
  "Table_S4C"          = Table_S4C,
  "Table_S5A"          = Table_S5A,
  "Table_S5B"          = Table_S5B,
  "Table_S5C"          = Table_S5C,
  "Table_S5D_Cases"    = Table_S5D_Cases,
  "Table_S6A"          = Table_S6A,
  "Table_S6B"          = Table_S6B,
  "Table_S7A"          = Table_S7A,
  "Table_S7B"          = Table_S7B,
  "Table_S7C"          = Table_S7C,
  "Table_S7D"          = Table_S7D,
  "Table_S8A"          = Table_S8A,
  "Table_S8B"          = Table_S8B,
  "Table_S8C"          = Table_S8C,
  "Table_S9A"          = Table_S9A,
  "Table_S9B"          = Table_S9B,
  "Table_S10A"         = Table_S10A,
  "Table_S10B"         = Table_S10B,
  "Table_S10C_Summary" = Table_S10C_Summary,
  "Table_S10C_PerSNP"  = Table_S10C_PerSNP
)

for (nm in names(sheets_list)) {
  write_tsv(sheets_list[[nm]], file.path(OUT_TSV, paste0(nm, ".tsv")), na = "NA")
}

# Also write top-level Table_S1..S10 TSV aliases for main tables where single-sheet or primary sheet
file.copy(file.path(OUT_TSV, "Table_S2A.tsv"), file.path(OUT_TSV, "Table_S2.tsv"), overwrite = TRUE)
file.copy(file.path(OUT_TSV, "Table_S3B.tsv"), file.path(OUT_TSV, "Table_S3.tsv"), overwrite = TRUE)
file.copy(file.path(OUT_TSV, "Table_S4A.tsv"), file.path(OUT_TSV, "Table_S4.tsv"), overwrite = TRUE)
file.copy(file.path(OUT_TSV, "Table_S5A.tsv"), file.path(OUT_TSV, "Table_S5.tsv"), overwrite = TRUE)
file.copy(file.path(OUT_TSV, "Table_S6A.tsv"), file.path(OUT_TSV, "Table_S6.tsv"), overwrite = TRUE)
file.copy(file.path(OUT_TSV, "Table_S7A.tsv"), file.path(OUT_TSV, "Table_S7.tsv"), overwrite = TRUE)
file.copy(file.path(OUT_TSV, "Table_S8C.tsv"), file.path(OUT_TSV, "Table_S8.tsv"), overwrite = TRUE)
file.copy(file.path(OUT_TSV, "Table_S9B.tsv"), file.path(OUT_TSV, "Table_S9.tsv"), overwrite = TRUE)
file.copy(file.path(OUT_TSV, "Table_S10B.tsv"), file.path(OUT_TSV, "Table_S10.tsv"), overwrite = TRUE)

# Cover_Index sheet
Cover_Index <- tibble(
  Sheet_Name = names(sheets_list),
  Table_Group = sub("^Table_(S[0-9]+).*", "Table \\1", names(sheets_list)),
  Rows = vapply(sheets_list, nrow, integer(1)),
  Cols = vapply(sheets_list, ncol, integer(1)),
  Description = c(
    "27 Populus assemblies + Salix purpurea outgroup metadata, TE composition, functional zone shares/own coverage, and 1-Mb window TE-gene Spearman rho",
    "Bioinformatics software versions, key parameters, thresholds, and pipeline references",
    "Pan-TE consensus library summary by TE class (total, genomic-supported, SV-supported models, consensus length)",
    "Genus-wide species-balanced Top 12 TE family models across 27 Populus assemblies (bp/Mb)",
    "Top 40 SV-contributing TE family models x 4 structure classes (160 local-shift null tests, BH FDR)",
    "16 representative TE family models cross-assembly consistency across 26 query assemblies",
    "PlasH1-anchored 538,259 SV catalog summary by SV type (counts, length quantiles, carrier spectrum, overlapped genes)",
    "Per-assembly SV burden across 26 query assemblies and mean 21-mer presence",
    "Complete catalog of 1,041 inversions on PlasH1 coordinates with carrier counts and overlapped genes",
    "537,203 non-inversion SVs decomposed into 5 structural classes across records, variant bp, TE support bp, and SV types",
    "28 local-shift null enrichment tests (4 TE-containing structural classes x 7 TE major groups, BH FDR)",
    "Breakpoint distance to nearest candidate TE outer boundary & strict TE-interior depletion across 5 SV types",
    "Metadata for the 3 illustrative Chr01 deletion cases shown in Figure 3G",
    "Five-reference robustness summary (fixed 22 common queries across PlasH1, PtriH1, PnigH1, Pdav, PeupH1 + PlasH1 all-26 sensitivity)",
    "Claim-by-claim cross-reference robustness audit matrix (five references share 22 queries; not independent biological replicates)",
    "Deletion endpoint TE-edge clustering across covariate-matched models (All/Other x local/flank/joint) and 11 distance bins + +/-50 bp",
    "Per-chromosome excess near-edge (+/-50 bp) deletion endpoints and exact 0-bp O/E across all 19 PlasH1 chromosomes",
    "Deletion length-stratum contributions and LOO stability under the primary Other/joint model",
    "101-1,000 bp near-edge deletion crossing topologies (pre-specified single-edge vs exploratory multiple-edge) & outside non-TE excised span",
    "40 local-shift enrichment tests (8 TE groups x 5 gene-neighborhood zones, 2 kb promoter/downstream, BH FDR)",
    "All 351 unordered Populus assembly pairs: 9,461 core single-copy ortholog 2 kb promoter identity, paired coverage, and tree distance",
    "PlasH1-anchored 26 pairwise homologous promoter substitution vs anchored internal indel TE-SV attribution",
    "Populus trichocarpa PRJEB19784 27 developing xylem RNA-seq libraries and per-condition ASE counts",
    "All 66 high-confidence promoter TE-ASE candidate allele pairs with eggNOG functional annotation",
    "pg8609 (Potri.002G162400) 27-assembly 296 bp LINE segment typing and MP00274 (MYB70-like) motif scan",
    "pg8609 Salmon absolute H1/H2 TPM, estimated fragment counts, and H2 share across all 27 xylem libraries",
    "pg8609 3 control libraries deduplicated Q30 diagnostic SNP fragment counts & exact binomial 95% CI vs Salmon",
    "pg8609 6 symmetric coding diagnostic SNPs per-marker Q30 allele counts across 3 control libraries (0 conflicts)"
  )
)

wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10, fontName = "Arial")

hdr_style <- createStyle(
  fontName = "Arial", fontSize = 10, fontColour = "#FFFFFF",
  fgFill = "#1F4E79", halign = "center", valign = "center",
  textDecoration = "bold", border = "TopBottom", borderColour = "#1F4E79"
)
body_style <- createStyle(fontName = "Arial", fontSize = 9.5, valign = "center")

addWorksheet(wb, "Cover_Index")
writeData(wb, "Cover_Index", Cover_Index, headerStyle = hdr_style, keepNA = TRUE, na.string = "NA")
freezePane(wb, "Cover_Index", firstRow = TRUE)
setColWidths(wb, "Cover_Index", cols = 1:ncol(Cover_Index), widths = c(22, 14, 8, 8, 100))

for (nm in names(sheets_list)) {
  df_out <- sheets_list[[nm]]
  addWorksheet(wb, nm)
  writeData(wb, nm, df_out, headerStyle = hdr_style, keepNA = TRUE, na.string = "NA")
  freezePane(wb, nm, firstRow = TRUE)
  addStyle(wb, nm, style = body_style, rows = 2:(nrow(df_out) + 1L), cols = 1:ncol(df_out), gridExpand = TRUE)
  setColWidths(wb, nm, cols = 1:ncol(df_out), widths = "auto")
}

xlsx_path <- file.path(OUT_TAB, "Supplementary_Tables_S1_to_S10.xlsx")
saveWorkbook(wb, xlsx_path, overwrite = TRUE)
cat(sprintf("[OK] Saved %s (%d bytes, %d worksheets including Cover_Index)\n",
            xlsx_path, file.info(xlsx_path)$size, length(sheets_list) + 1L))
cat("=== ALL NUMERICAL ASSERTIONS PASSED ===\n")
