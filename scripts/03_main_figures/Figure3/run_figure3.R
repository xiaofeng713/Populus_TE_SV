arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", arg), winslash = "/"))
OUT3 <- dirname(HERE)
PROJ <- dirname(dirname(OUT3))
BASE <- file.path(PROJ, "Codex_v008_Fig5_Promoter_Divergence", "figure3")
LAY <- file.path(BASE, "layout_210mm_readonly")
PKG3 <- file.path(BASE, "original_included")
P3 <- file.path(OUT3,"panels")
QA3 <- file.path(OUT3,"qa")
tools_path <- file.path(dirname(OUT3), "Figure5_v003_Codex", "code", "plot_tools.R")
source(tools_path)
Sys.setenv(FIG3_PKG = PKG3, FIG3_OUT = OUT3)
source(file.path(LAY,"common.R"))
TE_COL <- TE_COL[names(TE_COL) != "Caulimovirus"]
th <- th + theme(text = element_text(family = "Arial"))

orig_read <- read_pkg
display_keys <- c("te_group", "content", "case_te")
read_pkg <- function(key) {
  if (key %in% display_keys) return(fread(file.path(BASE, FILES[[key]]), encoding = "UTF-8"))
  orig_read(key)
}
g_all <- read_pkg("te_group")
e_all <- read_pkg("content")
t_all <- read_pkg("case_te")
FULL_BP <- sum(g_all$assigned_bp)
stopifnot(FULL_BP == 953266856, g_all[group == "ambiguous", assigned_bp] == 289,
          g_all[group == "LTR", assigned_bp] == 603070724, g_all[group == "LTR", records_with_support] == 210832,
          all(abs(g_all$share_all_supported_bp - g_all$assigned_bp/FULL_BP) < 1e-12),
          !any(g_all$group == "Caulimovirus"), !any(e_all$group == "Caulimovirus"), !any(t_all$group == "Caulimovirus"),
          all(e_all$q_family == "4_modes_x_7_display_groups_including_ambiguous"), nrow(e_all) == 28L)
saved <- list()
save_panel <- function(p, name, width, height) {
  saved[[name]] <<- list(p = p, w = width, h = height)
}
source_adapt <- function(file) {
  for (e in parse(file)) {
    call <- if (is.call(e)) as.character(e[[1]])[1] else ""
    if (call == "source") next
    if (basename(file) == "panel_D_te_group.R") {
      if (call == "<-" && identical(e[[2]], as.name("TOT_BP"))) {
        assign("TOT_BP", FULL_BP, envir = .GlobalEnv); next
      }
      if (call == "cat") next
    }
    eval(e, envir = .GlobalEnv)
  }
}
grDevices::cairo_pdf(probe <- tempfile(fileext = ".pdf"), 210/25.4, 340/25.4, family = "Arial")
for (f in c("panel_A_landscape.R", "panel_B_class_measures.R", "panel_C_by_svtype.R",
            "panel_D_te_group.R", "panel_E_material.R", "panel_F_breakpoint.R", "panel_G_cases.R"))
  source_adapt(file.path(LAY,f))
dev.off(); unlink(probe)
stopifnot(length(saved) == 7L)
obj <- function(n) saved[[n]]$p
A <- obj("A_landscape"); B <- obj("B_class_measures"); C <- obj("C_class_by_svtype")
D <- obj("D_te_group"); E <- obj("E_material"); F <- obj("F_breakpoint"); G <- obj("G_cases")

bottom <- theme(legend.position = "bottom", legend.direction = "horizontal",
  legend.text = element_text(size = 6), legend.title = element_blank(),
  plot.title = element_text(size = 8, face = "bold"), plot.margin = margin(3,4,3,4,"pt"))
B <- B + labs(title = "B") + bottom + guides(fill = guide_legend(ncol = 1, byrow = TRUE))
C <- C + labs(title = "C") + bottom + guides(fill = guide_legend(ncol = 1, byrow = TRUE)) +
  scale_x_discrete(labels = c(DEL = "DEL", CXSV = "CXSV", INS = "INS\n(pure)", INS_replacement = "INS\n(repl.)"))
E <- E + labs(title = "E", x = "Classified records (%)") + bottom + guides(fill = guide_legend(ncol = 1, byrow = TRUE)) +
  scale_x_continuous(limits = c(0, 1.4), breaks = c(0,.5,1), labels = c("0","50","100"), expand = c(0,0))
D1 <- D[[1]] + labs(title = "D", x = "Supported sequence (Mb)") + theme(plot.title = element_text(size = 8, face = "bold"))
D1$data$lab <- sub(" .*", "", D1$data$lab)
D1 <- D1 + scale_y_discrete(labels = c(LTR="LTR",LINE="LINE",SINE="SINE",Helitron="Helitron",
                                      `Other DNA transposon`="Other DNA",`Unclassified TE`="Unclass."))
D2 <- D[[2]] + bottom + guides(fill = guide_colourbar(direction = "horizontal", barwidth = unit(30,"mm"),
                barheight = unit(2.5,"mm"), title.position = "top", display = "rectangles", nbin = 60)) +
  scale_y_discrete(labels = c(single_element_boundary="SEB", partial_element="PE", multi_element_segment="MES",
                             te_within_larger_event="TWL",no_qualifying_element="NQE")) +
  scale_x_discrete(labels = c(LTR="LTR",LINE="LINE",SINE="SINE",Helitron="Helitron",
                              `Other DNA transposon`="DNA",`Unclassified TE`="Uncl.")) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 5.5),
        axis.text.y = element_text(size = 5.5),
        legend.title = element_text(size = 5.7), legend.text = element_text(size = 5.6))
stopifnot(nrow(D2$data) == 24L,
  identical(D2$data$q, e_all[!group %chin% c("ambiguous","Caulimovirus"), q_p_two_sided]))
D <- flush_assembly((D1/D2) + plot_layout(heights = c(.9,1.1)))
A[[1]] <- A[[1]] + labs(title = "A")
F[[1]] <- F[[1]] + labs(title = "F") + theme(legend.position = "bottom", legend.direction = "horizontal", legend.title = element_blank())
# Draw null-reference ticks as vectors rather than the '|' glyph used by
# shape 124. They remain centered on the exact same source values.
fsmall <- F[[2]]
for (i in 1:3) {
  fp <- fsmall[[i]]
  tick_idx <- c(2,2,1)[i]
  tick_x <- as.name(c("null_median_mean_bp", "null_pct", "nul_pct")[i])
  fp$layers[[tick_idx]] <- geom_segment(data = fp$data,
    aes(x = !!tick_x, xend = !!tick_x, y = as.numeric(sv_type) - .16, yend = as.numeric(sv_type) + .16),
    linewidth = .30, colour = "grey35", inherit.aes = FALSE)
  fsmall[[i]] <- fp
}
F[[2]] <- fsmall
G[[1]] <- wrap_elements(full = textGrob("G", x = unit(1,"pt"), hjust = 0,
  gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold")))

# Harmonize inherited text layers without changing their labels or values.
font_floor <- function(p) {
  if (inherits(p, "patchwork")) p$patches$plots <- lapply(p$patches$plots, font_floor)
  if (inherits(p, "ggplot")) {
    for (i in seq_along(p$layers)) if (inherits(p$layers[[i]]$geom,"GeomText")) {
      z <- p$layers[[i]]$aes_params$size
      if (is.numeric(z) && length(z) == 1L && z < 1.95) p$layers[[i]]$aes_params$size <- 1.95
      p$layers[[i]]$aes_params$family <- "Arial"
    }
    p <- p + theme(text = element_text(family = "Arial"),
                   plot.background = element_rect(fill = "white", colour = NA))
  }
  p
}
figs <- lapply(list(A=A,B=B,C=C,D=D,E=E,F=F,G=G), font_floor)
stand_w <- c(210,52.5,52.5,52.5,52.5,210,210)
stand_h <- c(64,118,118,118,118,90,60)
for (i in seq_along(figs)) render_plot(figs[[i]], file.path(P3, names(figs)[i]), stand_w[i], stand_h[i])

# Retain the 210 mm A / B-C-D-E / F / G composition. B/C/E are
# ordinary aligned patchwork children; D is intentionally a two-track group.
row <- wrap_plots(figs[c("B","C","D","E")], nrow = 1, widths = rep(1,4)) +
  plot_annotation(theme = theme(plot.margin = margin(0,0,0,0,"pt")))
fig <- combine_grid(210, c(64,3,118,3,90,2,60), list(A=figs$A, BCDE=row, F=figs$F, G=figs$G),
                    c(1,3,5,7), rep(1,4))
dims <- measure_drawn(fig,210,340)
fwrite(dims,file.path(QA3,"alignment_rectangles.tsv"),sep="\t")
pb <- dims[slot == "BCDE" & grepl("^panel", name)]
pb[, width := r-l]
bcde <- pb[order(l,-t)]
stopifnot(nrow(bcde) == 5L)
bce <- bcde[c(1,2,5)]
ap <- dims[slot == "A" & grepl("^panel", name)][order(-t)]
fp <- dims[slot == "F" & grepl("^panel", name)][order(-t,l)]
gp <- dims[slot == "G" & grepl("^panel", name)][order(-t,l)]
stopifnot(max(abs(c(bcde$t[3] - bce$t[1], bcde$b[4] - bce$b[1]))) < 1.5)
boxes <- c(take_boxes(bce, c("B","C","E")),
  take_boxes(bcde[3:4],c("D_support","D_enrichment")),
  take_boxes(ap,c("A_counts","A_fraction")),
  take_boxes(fp,c("F_ecdf","F_median","F_50bp","F_interior")),
  take_boxes(gp,c("G_path1","G_path2","G_path3","G_te1","G_te2","G_te3")))
audit_geometry(boxes,210,340,QA3,
  rows=list(c("B","C","E"),c("F_median","F_50bp","F_interior"),
    c("G_path1","G_path2","G_path3"),c("G_te1","G_te2","G_te3")),
  cols=list(c("A_counts","A_fraction"), c("D_support","D_enrichment"),
    c("G_path1","G_te1"),c("G_path2","G_te2"),c("G_path3","G_te3")),exemptions=list(
  list(panels=c("B","C","E"), checks=c("horizontal-gutter"),
       reason="D is a separate two-track TE-quantity/enrichment group between C and E.")))
render_plot(fig,file.path(OUT3,"Figure3_assembled"),210,340)
cat("Figure 3 v004 210 x 340 mm. Display LTR: 603,070,724 bp; included-source denominator: 953,266,856 bp.\n")
print(sessionInfo())
