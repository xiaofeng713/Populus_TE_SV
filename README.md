# Populus_TE_SV: Patterns of transposable element–associated structural variation and promoter divergence in the *Populus* pangenome




Analysis and figure-reproduction codebase accompanying the manuscript:




> **Patterns of transposable element–associated structural variation and promoter divergence in the *Populus* pangenome**.




## Repository Structure




```text
github_repo_populus_te_sv/
├── config/
│   └── TE_SV_palette.tsv                         # Official Vivid-A color palette
├── scripts/
│   ├── 01_sv_te_classification/                  # 5-class SV–TE decomposition (classify.py), null models & threshold sensitivity
│   ├── 02_family_enrichment_null/                # 10,000-round local-shift TE family enrichment (Numba-accelerated)
│   ├── 03_main_figures/                          # R scripts for Main Figures 1–7
│   └── 04_supplementary_figures_and_tables/      # R scripts for Supplementary Figures S1–S11 & Tables S1–S10
├── environment.yml                               # Conda environment (Python 3 + R 4.5.2 dependencies)
├── CITATION.cff                                  # Citation metadata for Zenodo archival DOI
└── LICENSE                                       # MIT License
```




## Core Methods Implemented




1. **Five-class mutually exclusive SV–TE structural decomposition** (`scripts/01_sv_te_classification/classify.py`):
   - Qualifying element cutoff: `L_overlap >= max(50 bp, 0.10 * L_candidate)` (with outer-nested element filtering).
   - Dual coverage cutoffs `g_min = 0.95`, `f_min = 0.95`, and boundary tolerance `T = min(500 bp, max(20 bp, 0.05 * L_event))`.
   - Sensitivity verification (`09_threshold_sensitivity.py`) across `T100`, `g90`, `f90`, and `both90`.
2. **Exact family-level local-shift enrichment** (`scripts/02_family_enrichment_null/null_core.py`):
   - Same-chromosome ±1 Mb local shifts (10,000 rounds); exact `log2(p_obs / p_exp)` with **no pseudocount** (`NA` when `p_obs == 0` or `p_exp == 0`); two-sided empirical `P = min(1, 2 * min(p_lo, p_hi))`; Benjamini–Hochberg FDR.
3. **Publication-grade figure & table generation** (`scripts/03_main_figures/`, `scripts/04_supplementary_figures_and_tables/`):
   - Unified 4-tier Arial typography (`12 / 8 / 7 / 6 pt`) and Vivid-A palette (`config/TE_SV_palette.tsv`).




## Data Availability




- **28 public genome assemblies** (27 *Populus* + *Salix purpurea* outgroup): sources, DOIs, repository accessions, and BUSCO v6.1.0 metrics are listed in `Additional file 2 (Table S1)`.
- **27 developing xylem RNA-seq libraries** (*P. trichocarpa*): ENA `PRJEB19784` (`ERR1864465–ERR1864491`).
- **Derived datasets** (9,061-model pan-TE consensus FASTA `panTE_candidate_v1.fa`, Supplementary TSVs, BUSCO QC tables, and Main Figure source data): archived on Zenodo at `[INSERT ZENODO DATA DOI]`.




## License




Released under the **MIT License** (see `LICENSE`).



