#!/usr/bin/env Rscript
# Figure contract: describe TE landscape variation across a fixed phylogenetic
# context, then resolve that landscape into abundant pan-library family models.
# a = existing rooted topology; b = mutually exclusive ACGT sequence coverage;
# c = top-20 pan-library model coverage. No inference of causality or divergence time.
# Archetype: asymmetric quantitative composite, a/b above a full-width c.
# Statistical unit: assembly/haplotype. No inferential tests or error bars apply.
# Scientific summaries and species-balanced model ranking are supplied upstream.
# R alone renders the panels, assembly, PNG previews and vector exports.
# Final contract: 183 x 230 mm, Arial, editable SVG/PDF, all glyphs >= 5 pt.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1], winslash = "/", mustWork = TRUE) else "A:/Populus_TE"
stage <- if (length(args) > 1) args[2] else "all"
stopifnot(stage %in% c("topology", "panels", "all"))
out <- file.path(root, "09_Analysis_Results/Part1_TE_Landscape")
data_dir <- file.path(out, "source_data")
figure_dir <- file.path(out, "figures")
qa_dir <- file.path(out, "figure_qa")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "10_Scripts/TE/palette.R"))
skill_dir <- Sys.getenv("NATURE_FIGURE_SKILL", "C:/Users/xiaoy/.codex/skills/nature-figure")
python_qa <- Sys.getenv("FIGURE_QA_PYTHON", "E:/forge/python.exe")
source(file.path(skill_dir, "scripts/panel_alignment.R"))
for (pkg in c("ggplot2", "patchwork", "ape", "svglite", "ragg", "jsonlite", "systemfonts")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
}
stopifnot(file.exists(systemfonts::match_fonts("Arial")$path))

read_source <- function(name, columns) {
  path <- file.path(data_dir, name)
  if (!file.exists(path)) stop("Required scientific source data not ready: ", path)
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "", na.strings = c("NA", ""))
  if (!all(columns %in% names(x))) stop("Missing columns in ", name, ": ", paste(setdiff(columns, names(x)), collapse = ", "))
  x
}
summary <- if (stage == "topology") {
  read.delim(file.path(root, "00_Project_Info/TE_analysis_units.tsv"), stringsAsFactors = FALSE)
} else read_source("genome_summary.tsv", c("unit_id", "scientific_name", "assembly_code", "haplotype", "analysis_role", "acgt_bp"))
stopifnot(nrow(summary) == 28L, !anyDuplicated(summary$unit_id))
if (stage != "topology") {
composition <- read_source("composition.tsv", c("unit_id", "category", "bp"))
coverage <- read_source("model_coverage.tsv", c("unit_id", "library", "model_id", "category", "bp_per_Mb"))
top20 <- read_source("top20_models.tsv", c("model_id", "category", "mean_bp_per_Mb", "rank"))
top20 <- top20[order(top20$rank), ]
stopifnot(nrow(summary) == 28L, !anyDuplicated(summary$unit_id), nrow(top20) == 20L,
          !anyDuplicated(top20$model_id), identical(as.integer(top20$rank), 1:20),
          all(top20$category %in% te_levels), all(composition$category %in% te_levels),
          all(is.finite(composition$bp)), all(composition$bp >= 0))
}

tree <- ape::read.tree(file.path(root, "05_Orthology/OrthoFinder/Results_Oct20/Species_Tree/SpeciesTree_rooted.txt"))
stopifnot(length(tree$tip.label) == 28L, setequal(tree$tip.label, summary$unit_id))
# Keep the supplied child order and topology; tip 1 is bottom. Branch lengths
# and internal support values are intentionally not encoded by this cladogram.
n_tips <- length(tree$tip.label)
children <- split(tree$edge[, 2], tree$edge[, 1])
root_node <- setdiff(tree$edge[, 1], tree$edge[, 2])[1]
node_height <- rep(NA_real_, n_tips + tree$Nnode)
node_y <- node_height
node_height[seq_len(n_tips)] <- 0
node_y[seq_len(n_tips)] <- seq_len(n_tips)
visit <- function(node) {
  if (node <= n_tips) return(invisible(NULL))
  kids <- children[[as.character(node)]]
  for (kid in kids) visit(kid)
  node_height[node] <<- max(node_height[kids]) + 1
  node_y[node] <<- mean(range(node_y[kids]))
}
visit(root_node)
node_x <- max(node_height) - node_height
tree_segments <- do.call(rbind, lapply(names(children), function(parent) {
  parent <- as.integer(parent)
  kids <- children[[as.character(parent)]]
  rbind(data.frame(x = node_x[parent], xend = node_x[kids], y = node_y[kids], yend = node_y[kids]),
        data.frame(x = node_x[parent], xend = node_x[parent], y = min(node_y[kids]), yend = max(node_y[kids])))
}))
tip_info <- summary[match(tree$tip.label, summary$unit_id), ]
tip_info$y <- seq_len(n_tips)
tip_info$short_species <- sub("^Populus ", "P. ", sub("^Salix ", "S. ", tip_info$scientific_name))
tip_info$sample_tag <- ifelse(grepl("^SP19_", tip_info$unit_id), "SP19",
                              ifelse(grepl("^HR9_", tip_info$unit_id), paste("HR9", tip_info$haplotype), "OUT"))
tip_info$plot_label <- sprintf("italic('%s')~'%s'", tip_info$short_species, tip_info$sample_tag)
# Botanical rank abbreviations are upright, while genus/species/epithet are italic.
rank_row <- grepl(" var. ", tip_info$short_species, fixed = TRUE)
for (i in which(rank_row)) {
  parts <- strsplit(tip_info$short_species[i], " var. ", fixed = TRUE)[[1]]
  tip_info$plot_label[i] <- sprintf("italic('%s')~'var.'~italic('%s')~'%s'", parts[1], parts[2], tip_info$sample_tag[i])
}
label_expr <- parse(text = tip_info$plot_label)
write.table(tip_info[, c("unit_id", "scientific_name", "sample_tag", "y")],
            file.path(qa_dir, "plot_sample_order.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Keep all supplied rows; no visual filtering or subset-derived statistics.
if (stage != "topology") {
composition$y <- match(composition$unit_id, tree$tip.label)
composition$category <- factor(composition$category, levels = te_levels)
stopifnot(!anyNA(composition$y))
observed <- aggregate(bp ~ unit_id, composition, sum)
stopifnot(all(abs(observed$bp - summary$acgt_bp[match(observed$unit_id, summary$unit_id)]) <= 1))
composition <- composition[order(composition$y, composition$category), ]
composition$xmax <- ave(composition$bp / 1e6, composition$unit_id, FUN = cumsum)
composition$xmin <- composition$xmax - composition$bp / 1e6
composition$ymin <- composition$y - .35
composition$ymax <- composition$y + .35

pan_units <- summary$unit_id[summary$unit_id != "OUT_Spur"]
heat <- coverage[coverage$library == "Populus" & coverage$model_id %in% top20$model_id, ]
stopifnot(!anyDuplicated(paste(heat$unit_id, heat$model_id)),
          setequal(heat$unit_id, pan_units), nrow(heat) <= 27L * 20L,
          all(is.finite(heat$bp_per_Mb)), all(heat$bp_per_Mb >= 0))
# The outgroup has a separate library, so construct explicit NA, never zero.
grid_data <- expand.grid(unit_id = tree$tip.label, model_id = top20$model_id, stringsAsFactors = FALSE)
heat <- merge(grid_data, heat, by = c("unit_id", "model_id"), all.x = TRUE, sort = FALSE)
zero_cells <- is.na(heat$bp_per_Mb) & heat$unit_id != "OUT_Spur"
heat$bp_per_Mb[zero_cells] <- 0
heat$bp[zero_cells] <- 0
heat$library[zero_cells] <- "Populus"
heat$category[zero_cells] <- top20$category[match(heat$model_id[zero_cells], top20$model_id)]
stopifnot(all(is.na(heat$bp_per_Mb) == (heat$unit_id == "OUT_Spur")))
heat$x <- match(heat$model_id, top20$model_id)
heat$y <- match(heat$unit_id, tree$tip.label)
heat$display_value <- log10(1 + heat$bp_per_Mb)
top20$x <- seq_len(20)
top20$y <- 29
top20$colour <- unname(te_palette[top20$category])
write.table(heat[, c("unit_id", "model_id", "bp_per_Mb", "display_value", "x", "y")],
            file.path(qa_dir, "heatmap_display_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

pt_mm <- 72.27 / 25.4
theme_te <- function() {
  theme_classic(base_size = 6.5, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = .22), axis.ticks = element_line(linewidth = .22),
          axis.text = element_text(size = 6.2, colour = "#222222"),
          axis.title = element_text(size = 6.5), axis.ticks.length = unit(1.0, "mm"),
          legend.title = element_text(size = 6.3), legend.text = element_text(size = 6.0),
          legend.key.size = unit(2.5, "mm"), legend.spacing.x = unit(1.3, "mm"),
          legend.margin = margin(1, 1, 1, 1), legend.box.spacing = unit(2, "mm"),
          plot.margin = margin(3, 3, 3, 3), plot.tag = element_text(size = 8, face = "bold"),
          plot.tag.position = "topleft", panel.grid = element_blank())
}
theme_set(theme_te())
y_scale <- function() scale_y_continuous(limits = c(.3, 28.7), breaks = 1:28, expand = c(0, 0))

p_a <- ggplot() +
  geom_segment(data = tree_segments, aes(x = x, xend = xend, y = y, yend = yend), linewidth = .25, colour = "#333333") +
  geom_text(data = tip_info, aes(x = max(node_x) + .45, y = y, label = plot_label),
            parse = TRUE, hjust = 0, size = 6.3 / pt_mm, family = "Arial") +
  y_scale() + scale_x_continuous(limits = c(-.3, max(node_x) + 17.5), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, tag = "a") +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())

if (stage != "topology") {
p_b <- ggplot(composition) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = category),
            colour = "#777777", linewidth = .08) +
  scale_fill_manual(values = te_palette, breaks = te_levels, drop = FALSE, name = NULL) +
  y_scale() + scale_x_continuous(expand = expansion(mult = c(0, .015))) +
  labs(x = "ACGT sequence (Mb)", y = NULL, tag = "b") +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(linewidth = .16))) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        legend.position = "bottom")

p_c <- ggplot(heat, aes(x = x, y = y)) +
  geom_tile(aes(fill = display_value), width = .96, height = .96) +
  geom_tile(data = heat[is.na(heat$display_value), ], aes(colour = "NA (separate library)"),
            fill = not_comparable_colour, width = .96, height = .96, linewidth = .12) +
  geom_tile(data = top20, aes(x = x, y = y), inherit.aes = FALSE, fill = top20$colour, width = .96, height = .32) +
  scale_fill_gradientn(colours = coverage_colours, na.value = not_comparable_colour,
                       name = "log10(1 + coverage [bp/Mb])", limits = c(0, max(heat$display_value, na.rm = TRUE)),
                       breaks = 0:5) +
  scale_colour_manual(values = c("NA (separate library)" = not_comparable_colour), name = NULL) +
  scale_x_continuous(breaks = 1:20, labels = top20$model_id, limits = c(.5, 20.5), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:28, labels = label_expr, limits = c(.5, 29.45), expand = c(0, 0)) +
  labs(x = "Pan-TE family models", y = NULL, tag = "c") +
  guides(fill = guide_colourbar(order = 1, title.position = "top", display = "rectangles", nbin = 128,
                               barwidth = unit(48, "mm"), barheight = unit(2.5, "mm")),
         colour = guide_legend(order = 2, override.aes = list(fill = not_comparable_colour))) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 6.0),
        axis.text.y = element_text(size = 6.2), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "bottom", legend.box = "horizontal", legend.box.just = "center")
}

run_qa <- function(name, argv, output_path = NULL, allow_failure = FALSE) {
  script <- file.path(skill_dir, "scripts", name)
  command <- c(shQuote(script), vapply(argv, shQuote, character(1)))
  output <- suppressWarnings(system2(python_qa, command, stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  if (!is.null(output_path)) writeLines(output, output_path, useBytes = TRUE)
  if (is.null(output_path)) message(paste(output, collapse = "\n")) else message(name, " exit ", status, "; report: ", basename(output_path))
  if (status != 0L && !allow_failure) stop("QA failed: ", name, " (exit ", status, ")")
  invisible(output)
}

audit_rendered_text <- function(pdf_path, filename) {
  # Preserve the mandated Tf-only audit, including its Cairo 1-pt false positives.
  run_qa("audit_pdf_text.py", c(pdf_path, "--min-pt", "5", "--json"),
         file.path(qa_dir, paste0(filename, ".pdf-text-operators.json")), allow_failure = TRUE)
  # PyMuPDF applies the text matrix and current transform to report actual sizes.
  # This inspects final PDF geometry only; it never renders or changes the figure.
  code <- paste(
    "import fitz,json,sys; d=fitz.open(sys.argv[1]);",
    "s=[s for p in d for b in p.get_text('dict')['blocks'] if 'lines' in b for l in b['lines'] for s in l['spans'] if s['text'].strip()];",
    "m=min(x['size'] for x in s);",
    "r={'method':'PyMuPDF actual rendered spans including text matrices','minimum_pt':m,'minimum_required_pt':5,'span_count':len(s),'fonts':sorted(set(x['font'] for x in s)),'pass':m>=5,'operator_audit_note':'Cairo uses Tf=1 with scaling in Tm; the retained Tf-only report is not a rendered-size pass'};",
    "print(json.dumps(r,indent=2)); sys.exit(0 if m>=5 else 1)"
  )
  output <- suppressWarnings(system2(python_qa, c("-c", shQuote(code), shQuote(pdf_path)), stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")
  writeLines(output, file.path(qa_dir, paste0(filename, ".pdf-text.json")))
  if (!is.null(status) && status != 0L) stop("Actual rendered PDF text is below the 5 pt floor")
  message("Actual PDF glyph size: ", jsonlite::fromJSON(paste(output, collapse = "\n"))$minimum_pt, " pt")
}

audit_collisions_cairo <- function(pdf_path, filename) {
  raw_report <- file.path(qa_dir, paste0(filename, ".collision-raw.json"))
  run_qa("audit_figure_collisions.py", c(pdf_path, "--json-out", raw_report), allow_failure = TRUE)
  # Cairo batches separated labels into one trace. Split only discontinuous
  # glyph runs before using the unchanged collision algorithm and thresholds.
  code <- paste(c(
    "import pymupdf as fitz,runpy,sys",
    "original=fitz.Page.get_texttrace",
    "def contiguous_traces(page):",
    "    result=[]",
    "    for trace in original(page):",
    "        groups=[]; group=[]; prev=None; dx,dy=trace['dir']; size=trace['size']",
    "        for char in trace.get('chars',()):",
    "            origin=char[2]",
    "            if prev is not None:",
    "                vx,vy=origin[0]-prev[0],origin[1]-prev[1]",
    "                along=vx*dx+vy*dy; across=abs(-vx*dy+vy*dx)",
    "                if across>0.5 or along>size*1.5 or along < -0.5:",
    "                    groups.append(group); group=[]",
    "            group.append(char); prev=origin",
    "        if group: groups.append(group)",
    "        for group in groups:",
    "            t=dict(trace); t['chars']=tuple(group)",
    "            boxes=[c[3] for c in group]",
    "            t['bbox']=(min(b[0] for b in boxes),min(b[1] for b in boxes),max(b[2] for b in boxes),max(b[3] for b in boxes))",
    "            result.append(t)",
    "    return result",
    "fitz.Page.get_texttrace=contiguous_traces",
    "script=sys.argv[1]; sys.argv=sys.argv[1:]; runpy.run_path(script,run_name='__main__')"
  ), collapse = "\n")
  launcher <- paste0("exec(__import__('base64').b64decode('", gsub("[\r\n]", "", jsonlite::base64_enc(charToRaw(code))), "'))")
  report <- file.path(qa_dir, paste0(filename, ".collision-audit.json"))
  overlay <- file.path(qa_dir, paste0(filename, ".collision-audit.pdf"))
  # A passing audit does not emit an overlay; clear only this generated stale QA
  # overlay so a diagnostic from an older rendering cannot masquerade as current.
  if (file.exists(overlay)) unlink(overlay)
  output <- suppressWarnings(system2(python_qa, c("-c", shQuote(launcher),
                  shQuote(file.path(skill_dir, "scripts/audit_figure_collisions.py")),
                  shQuote(pdf_path), "--json-out", shQuote(report), "--overlay-pdf",
                  shQuote(overlay)), stdout = TRUE, stderr = TRUE))
  message(paste(output, collapse = "\n"))
  status <- attr(output, "status")
  if (!is.null(status) && status != 0L) stop("Collision QA failed after Cairo trace normalization")
}

# The bundled R helper's gtable unit conversion may return zero for null units.
# Always refine its manifest with measured, resolved grid viewports on a Cairo
# device at the final physical export size. The backend-neutral auditor never draws.
audit_alignment <- function(plot, filename, width_mm, height_mm) {
  layout_path <- file.path(qa_dir, paste0(filename, ".alignment-layout.json"))
  exemptions <- list()
  # Only the helper's preliminary standard-PDF probe needs a registered alias;
  # delivered PDFs and the authoritative measurement both use actual Cairo Arial.
  grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)
  suppressWarnings(write_patchwork_panel_layout(plot, layout_path, width_mm / 25.4, height_mm / 25.4,
                            panel_ids = c("a", "b", "c"), row_groups = list(c("a", "b")), exemptions = exemptions))
  manifest <- jsonlite::read_json(layout_path, simplifyVector = FALSE)
  probe <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(probe, width = width_mm / 25.4, height = height_mm / 25.4, family = "Arial")
  on.exit({ if (dev.cur() > 1) dev.off(); unlink(probe) }, add = TRUE)
  grob <- patchwork::patchworkGrob(plot)
  grid.newpage(); grid.draw(grob); grid.force()
  viewport_names <- grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  writeLines(viewport_names, file.path(qa_dir, paste0(filename, ".viewports.txt")))
  entries <- grob$layout[grepl("^panel-[0-9]+$", grob$layout$name), , drop = FALSE]
  entries <- entries[order(entries$t, entries$l), ]
  for (i in seq_len(nrow(entries))) {
    row <- entries[i, ]
    vp <- sprintf("%s.%d-%d-%d-%d", row$name, row$t, row$r, row$b, row$l)
    if (!vp %in% viewport_names) stop("Unresolved panel viewport: ", vp)
    seekViewport(vp)
    lower <- deviceLoc(unit(0, "npc"), unit(0, "npc"), valueOnly = TRUE)
    upper <- deviceLoc(unit(1, "npc"), unit(1, "npc"), valueOnly = TRUE)
    manifest$panels[[i]]$bbox_pt <- c(lower$x, lower$y, upper$x, upper$y) * 72
    upViewport(0)
  }
  dev.off()
  manifest$measurement <- "Resolved grid panel viewports on final-size Cairo device; coordinates in PDF points"
  jsonlite::write_json(manifest, layout_path, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  run_qa("audit_panel_alignment.py", c(layout_path, "--json-out", file.path(qa_dir, paste0(filename, ".alignment.json")),
                                       "--overlay-svg", file.path(qa_dir, paste0(filename, ".alignment.svg")), "--strict"))
}

save_panel <- function(plot, filename, width_mm, height_mm, composite = FALSE) {
  prefix <- file.path(figure_dir, filename)
  if (composite) audit_alignment(plot, filename, width_mm, height_mm)
  svglite::svglite(paste0(prefix, ".svg"), width = width_mm / 25.4, height = height_mm / 25.4, bg = "white")
  print(plot); dev.off()
  grDevices::cairo_pdf(paste0(prefix, ".pdf"), width = width_mm / 25.4, height = height_mm / 25.4, family = "Arial", bg = "white")
  print(plot); dev.off()
  ragg::agg_png(paste0(prefix, ".png"), width = width_mm, height = height_mm, units = "mm", res = 300, background = "white")
  print(plot); dev.off()
  audit_rendered_text(paste0(prefix, ".pdf"), filename)
  audit_collisions_cairo(paste0(prefix, ".pdf"), filename)
}

run_qa("validate_figure.py", c(file.path(root, "10_Scripts/TE/part1_plot.R"), "--json"), file.path(qa_dir, "source-validation.json"))
# Inspect these independent outputs before calling the script with stage=all.
save_panel(p_a, "Figure1a_topology", 110, 110)
if (stage != "topology") {
p_b_standalone <- p_b + scale_y_continuous(limits = c(.3, 28.7), breaks = 1:28, labels = label_expr, expand = c(0, 0)) +
  theme(axis.text.y = element_text(size = 6.2))
save_panel(p_b_standalone, "Figure1b_composition", 183, 125)
save_panel(p_c, "Figure1c_model_coverage", 183, 120)
if (stage == "all") {
  fig <- p_a + p_b + p_c + plot_layout(design = "AB\nCC", widths = c(1.04, 1), heights = c(1, 1.08))
  save_panel(fig, "Figure1_TE_landscape", 183, 230, composite = TRUE)
}
jsonlite::write_json(list(
  backend = "R", width_mm = 183, height_mm = 230, font = "Arial", tip_count = 28,
  composition_categories = te_levels, top_models = top20$model_id,
  ranking = "Upstream equal-species mean bp_per_Mb, 20 highest ranked library models",
  rank_group_count = 19L, ranking_taxonomy = "P. alba var. pyramidalis belongs to the P. alba species group; labels retain the supplied taxon name",
  zero_filled_cells = sum(zero_cells), zero_rule = "Absent hits in the audited sparse Populus coverage table are zero; outgroup remains NA",
  outgroup = "OUT_Spur is NA in the pan-library heatmap, not zero",
  topology = "Supplied rooted topology; branch lengths and support values not displayed",
  all_source_rows_preserved = TRUE, omitted_display_models = "All but the upstream-selected top 20; complete model source data retained",
  uncertainty = "Not applicable: descriptive coverage of assembly/haplotype units, not replicate means",
  transform = "log10(1 + bp_per_Mb)", model_semantics = "Existing library model IDs, INT/LTR components merged upstream; not reclustered families",
  visual_qa = "Requires recorded human inspection of independent panels and final assembly"
), file.path(qa_dir, "figure_contract.json"), auto_unbox = TRUE, pretty = TRUE)
}
message("R rendering and automated QA completed for stage: ", stage)
