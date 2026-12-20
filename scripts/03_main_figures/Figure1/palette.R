# Fixed TE semantics for the project. White non-TE is not missing data.
te_palette <- c(
  "Gypsy" = "#378DBE", "Copia" = "#DD3125", "Other LTR" = "#564D86",
  "Helitron" = "#07B292", "TIR" = "#F88302", "LINE" = "#56B2C7",
  "SINE" = "#96D7B9", "Unclassified" = "#CCCCCC",
  "Class overlap" = "#E48D86", "Non-TE / unannotated" = "#FFFFFF"
)
te_levels <- names(te_palette)
coverage_colours <- c("#F3F8FC", "#C4DFEE", "#75B4D8", "#378DBE", "#12496D")
not_comparable_colour <- "#B3B3B3"
