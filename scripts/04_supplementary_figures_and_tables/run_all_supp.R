# Master orchestrator to reproduce ALL Supplementary Tables (S1-S10) and
# ALL Supplementary Figures (S1-S11) from frozen project source data.
# Run with: "E:\R\R-4.5.2\bin\Rscript.exe" run_all_supp.R

scr_dir <- "A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本"
scripts <- c(
  "make_Tables_S1_to_S10.R",
  sprintf("make_FigureS%d.R", 1:11)
)

for (s in scripts) {
  cat("\n====================================================\n")
  cat("Executing:", s, "\n")
  cat("====================================================\n")
  source(file.path(scr_dir, s), local = new.env(parent = globalenv()))
}
cat("\n=== ALL SUPPLEMENTARY TABLES AND FIGURES REPRODUCED SUCCESSFULLY ===\n")
