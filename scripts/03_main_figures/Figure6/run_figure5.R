arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", arg), winslash = "/"))
OUT <- dirname(HERE)
PROJECT <- dirname(dirname(OUT))
DATA <- file.path(PROJECT, "Codex_v008_Fig5_Promoter_Divergence", "data")
NEW_DATA <- file.path(PROJECT, "Codex_v009_Fig5_Plas26", "data")
OLD <- file.path(dirname(OUT), "Figure5_v002_Codex")
PKG <- file.path(DATA, "fig5ABC_original_included")
source(file.path(HERE, "plot_tools.R"))
MAP <- file.path(OUT, "data")
QA <- file.path(OUT, "qa")
dir.create(MAP, showWarnings = FALSE)

# Reuse the exact ABC display logic, against the reviewed byte-mirrored inputs.
common <- parse(file.path(OLD, "code", "common.R"))
for (e in common) {
  dst <- if (is.call(e) && identical(e[[1]], as.name("<-"))) as.character(e[[2]]) else ""
  if (dst %in% c("PROJECT", "PKG", "OUT")) next
  if (is.call(e) && identical(e[[1]], as.name("stopifnot"))) next
  eval(e)
}
abc <- readLines(file.path(OLD, "code", "panels_abcd.R"), warn = FALSE)
cut <- which(startsWith(abc, "DE <-"))
stopifnot(length(cut) == 1L)
eval(parse(text = abc[seq_len(cut - 1L)]))
figA[[2]] <- figA[[2]] + theme(legend.position = "bottom", legend.key.width = unit(11,"pt"),
                               legend.spacing.x = unit(2,"pt"))
figB <- figB + scale_fill_manual(values = setNames(c("#161616", "#FFFFFF"), COMP), labels = SCLAB) +
  scale_shape_manual(values = setNames(c(21, 23), COMP), labels = SCLAB) +
  theme(legend.position = "bottom", legend.key.width = unit(9, "pt")) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE))

df <- function(f) fread(file.path(DATA, f), encoding = "UTF-8")
U <- df("unit_order.tsv")[order(tree_order)]
D <- df("D_pairs.tsv")
stopifnot(nrow(U) == 27L, nrow(D) == choose(27, 2), uniqueN(D$pair_id) == 351L,
          D[method == "existing_PAF", .N] == 120L, D[method == "local_minimap2", .N] == 231L)
METH <- c(existing_PAF = "Whole-genome alignment", local_minimap2 = "Local promoter alignment")
WARM <- c(existing_PAF = "#DD3125", local_minimap2 = "#F88302")
TREND <- c(existing_PAF = "#A32016", local_minimap2 = "#B65300")
SHAPES <- c(existing_PAF = 21, local_minimap2 = 24)
stopifnot(all(D$method %chin% names(METH)), all(is.finite(D$distance)),
          all(D$median_identity >= 0 & D$median_identity <= 1),
          all(D$median_paired_coverage_evaluable >= 0 & D$median_paired_coverage_evaluable <= 1))
D[, method := factor(method, levels = names(METH))]

# D: both metrics mirror the same 351 pair rows. The 27 structural NAs
# are not data values. Outlines indicate PAF; the two symbols identify the
# mutually exclusive same-species and same-material-haplotype subsets.
M <- rbindlist(list(copy(D)[, `:=`(x = match(unit_1, U$unit_id), y = match(unit_2, U$unit_id))],
                     copy(D)[, `:=`(x = match(unit_2, U$unit_id), y = match(unit_1, U$unit_id))]))
stopifnot(nrow(M) == 702L, uniqueN(M, by = c("x","y")) == 702L, all(M$x != M$y),
          all(is.finite(M$x)), all(is.finite(M$y)), sum(M$same_species) == 22L,
          sum(M$same_material_H1_H2) == 8L)
M[, relation := fcase(same_material_H1_H2 == 1, "H1/H2", same_species == 1, "Same species")]
DIAG <- data.table(x = 1:27, y = 1:27)
MTHEME <- th + theme(axis.line = element_blank(), axis.ticks = element_blank(),
  axis.text.x = element_text(angle = 90, vjust = .5, hjust = 1, size = 5.5),
  axis.text.y = element_text(size = 5.5), legend.position = "bottom",
  legend.text = element_text(size = 5.5), legend.margin = margin(0,0,0,0),
  legend.box.margin = margin(0,0,0,0), legend.box.spacing = unit(1,"pt"),
  plot.margin = margin(2,3,1,3,"pt"))
heat <- function(field, display, limits, breaks, ramp) {
  z <- copy(M)[, value := 100 * get(field)]
  p <- ggplot(z, aes(x,y)) +
    geom_tile(aes(fill = value), colour = "#FFFFFF", linewidth = .12) +
    geom_tile(data = DIAG, fill = "#EBEBEB", colour = "white", linewidth = .12) +
    geom_tile(data = z[method == "existing_PAF"], fill = NA, colour = "#343434",
              width = .88, height = .88, linewidth = .13) +
    geom_point(data = z[!is.na(relation)], aes(shape = relation), colour = "#202020",
               fill = "#FFFFFF", size = 1.04, stroke = .22) +
    scale_shape_manual(values = c("Same species" = 21, "H1/H2" = 23), guide = "none") +
    scale_x_continuous(breaks = 1:27, labels = U$assembly_code, limits = c(.5,27.5), expand = c(0,0)) +
    scale_y_reverse(breaks = 1:27, labels = U$assembly_code, limits = c(27.5,.5), expand = c(0,0)) +
    scale_fill_gradientn(colours = ramp, limits = limits, breaks = breaks,
      labels = function(x) paste0(x, "%"),
      guide = guide_colourbar(barwidth = unit(37,"mm"), barheight = unit(2.0,"mm"),
                             display = "rectangles", nbin = 60)) +
    labs(x = NULL, y = NULL, title = display) + MTHEME +
    theme(plot.title = element_text(family = "Arial", size = 6.5, face = "plain", hjust = .5,
                                    margin = margin(b = 4, t = 1, unit = "pt")))
  gb <- ggplot_build(p)$data
  stopifnot(nrow(gb[[1]]) == 702L, nrow(gb[[2]]) == 27L, nrow(gb[[3]]) == 240L,
            nrow(gb[[4]]) == 22L, all(is.finite(z$value)), all(z$value >= limits[1] & z$value <= limits[2]))
  p
}
di <- heat("median_identity", "Sequence identity", c(90,100), c(90,95,100),
           c("#FFFAF7", "#E48D86", "#A32016"))
dc <- heat("median_paired_coverage_evaluable", "Paired coverage", c(25,100), c(25,50,75,100),
           c("#FFFAF3", "#FBBF80", "#B65300"))

# Concise matrix symbol key: each symbol occupies a non-data row.
keyD <- ggplot() +
  annotate("tile", x = 3, y = 1, width = 3.3, height = .47, fill = "white", colour = "#343434", linewidth = .2) +
  annotate("tile", x = 36, y = 1, width = 3.3, height = .47, fill = "#E48D86") +
  annotate("tile", x = 70, y = 1, width = 3.3, height = .47, fill = "#EBEBEB") +
  annotate("point", x = 94, y = 1, shape = 21, size = 1.7, stroke = .27, fill = "white") +
  annotate("point", x = 117, y = 1, shape = 23, size = 1.7, stroke = .27, fill = "white") +
  annotate("text", x = c(6,39,73,97,120), y = 1,
           label = c(unname(METH), "No comparison", "Same species", "Same material H1/H2"),
           hjust = 0, size = 2.0, family = "Arial") +
  coord_cartesian(xlim = c(0,144), ylim = c(.2,1.8), expand = FALSE) + theme_void(base_family = "Arial") +
  theme(plot.margin = margin(0,2,0,2,"pt"))

metrics <- c("median_identity", "median_paired_coverage_evaluable")
Dlong <- melt(D[, c("pair_id","method","distance",metrics), with=FALSE],
  id.vars=c("pair_id","method","distance"), variable.name="metric",value.name="value")
setnames(Dlong,"distance","relative_distance")
Dlong[, value := 100 * value]
stopifnot(nrow(Dlong) == 702L, all(is.finite(Dlong$value)), all(is.finite(Dlong$relative_distance)))
fits <- Dlong[, {
  reg <- lm(value ~ relative_distance, data=.SD)
  xlim <- range(relative_distance)
  pred <- unname(predict(reg,newdata=data.frame(relative_distance=xlim)))
  list(n=.N, rho=unname(cor(relative_distance,value,method="spearman")),
    slope=unname(coef(reg)[2]),intercept=unname(coef(reg)[1]),
    x_min=xlim[1],x_max=xlim[2],y_min=pred[1],y_max=pred[2])
}, by=.(metric,method)]
setorder(fits,metric,method)
check <- Dlong[, {
  b <- cov(relative_distance,value)/var(relative_distance)
  list(beta=b,alpha=mean(value)-b*mean(relative_distance),
    r=cor(rank(relative_distance,ties.method="average"),rank(value,ties.method="average")))
}, by=.(metric,method)]
check <- merge(fits,check,by=c("metric","method"))
stopifnot(nrow(fits)==4L, sum(fits$n)==702L, all(fits$x_max>fits$x_min),
  max(abs(check$slope-check$beta))<1e-9, max(abs(check$intercept-check$alpha))<1e-9,
  max(abs(check$rho-check$r))<1e-12)
fwrite(fits[, .(metric,source=unname(METH[as.character(method)]),n,rho,slope,intercept,x_min,x_max)],
  file.path(MAP,"D_method_trend_statistics.tsv"),sep="\t")

scatter <- function(field, lab, lim, br) {
  d <- Dlong[metric == field]
  ft <- fits[metric == field]
  p <- ggplot(d, aes(relative_distance, value)) +
    geom_hline(yintercept = br, colour = "#E8E8E8", linewidth = .19) +
    geom_segment(data=ft,aes(x=x_min,xend=x_max,y=y_min,yend=y_max,colour=method,linetype=method),
                 inherit.aes=FALSE,show.legend=FALSE,linewidth=.55) +
    geom_point(aes(shape = method, fill = method), size = 1.45, stroke = .19, colour = "#593A32", alpha = .72) +
    scale_colour_manual(values=TREND,guide="none") +
    scale_linetype_manual(values=c(existing_PAF="solid",local_minimap2="22"),guide="none") +
    scale_shape_manual(values = SHAPES, breaks = names(METH), labels = METH, name = NULL) +
    scale_fill_manual(values = WARM, breaks = names(METH), labels = METH, name = NULL) +
    scale_x_continuous(breaks = c(0,.025,.05,.075), expand = expansion(mult = c(.035,.055))) +
    scale_y_continuous(limits = lim, breaks = br, expand = expansion(mult = c(.04,.065))) +
    labs(x = "DendroBLAST tree distance", y = lab) + th +
    theme(legend.position = "bottom", legend.key.width = unit(10,"pt"),
          legend.spacing.x = unit(3,"pt"), plot.margin = margin(1,4,3,3,"pt"))
  bb <- ggplot_build(p)$data
  gb <- bb[[3L]]; trend <- bb[[2L]]
  stopifnot(nrow(gb) == 351L, identical(gb$x,d$relative_distance), identical(gb$y,d$value),
            sum(gb$shape == 21) == 120L, sum(gb$shape == 24) == 231L,
            nrow(trend)==2L, identical(trend$x,ft$x_min), identical(trend$xend,ft$x_max),
            identical(trend$y,ft$y_min), identical(trend$yend,ft$y_max))
  p
}
si <- scatter("median_identity", "Median identity (%)", c(90,100), c(90,95,100))
sc <- scatter("median_paired_coverage_evaluable", "Median paired coverage (%)", c(0,102), c(0,25,50,75,100))

# C's exact source fill is preserved; this is just the scale/key for it.
cv <- data.table(x = seq(-4,4,length.out = 57))
cv[, fill := DIV(x)]
keyC <- ggplot(cv) + geom_tile(aes(x, .7, fill = fill), width = .146, height = .2) +
  annotate("text", x = c(-4,0,4), y = .45, label = c("<= -4","0",">= +4"),
           family = "Arial", size = 1.97, hjust = c(0,.5,1)) +
  annotate("text", x = -4, y = .91, label = "log2 O/E", family = "Arial", size = 1.97, hjust = 0) +
  annotate("text", x = 4, y = .91, label = "* q < .05; ** q < .01", family = "Arial", size = 1.97, hjust = 1) +
  scale_fill_identity() + coord_cartesian(xlim = c(-4.75,4.75), ylim = c(.24,1.05), expand = FALSE) +
  theme_void(base_family = "Arial")

source(file.path(HERE, "compose_v005.R"))
