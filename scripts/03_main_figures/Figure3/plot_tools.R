suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(grid); library(data.table)
  library(scales)
})
SKILL <- Sys.getenv("NATURE_FIGURE_SCRIPTS", "C:/Users/xiaoy/.codex/skills/nature-figure/scripts")
AUDIT_PY <- Sys.getenv("NATURE_FIGURE_AUDIT_PYTHON", "E:/forge/python.exe")
source(file.path(SKILL, "panel_alignment.R"))

to_grob <- function(p) {
  if (inherits(p, "patchwork")) patchworkGrob(p) else
    if (inherits(p, "ggplot")) ggplotGrob(p) else p
}
blank_tag <- function(label) {
  textGrob(label, x = unit(2, "pt"), y = unit(1, "npc") - unit(1, "pt"),
           just = c("left", "top"), gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 8))
}
combine_grid <- function(widths, heights, plots, rows, starts, ends = starts,
                         bottoms = rows) {
  stopifnot(length(plots) == length(rows), length(plots) == length(starts),
            !anyDuplicated(names(plots)), all(nzchar(names(plots))))
  # patchworkGrob() measures some text during construction; keep those
  # metrics on Cairo/Arial instead of implicitly opening the default PDF.
  grDevices::cairo_pdf(temp <- tempfile(fileext = ".pdf"), sum(widths)/25.4,
                       sum(heights)/25.4, family = "Arial")
  on.exit({dev.off(); unlink(temp)})
  g <- gtable::gtable(unit(widths, "mm"), unit(heights, "mm"))
  gtable::gtable_add_grob(g, lapply(plots, to_grob), t = rows, b = bottoms,
    l = starts, r = ends, name = paste0("slot-", names(plots)), clip = "off")
}
render_plot <- function(p, stem, w, h) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(paste0(stem, ".pdf"), p, width = w, height = h, units = "mm",
                 device = grDevices::cairo_pdf, family = "Arial", bg = "white", limitsize = FALSE)
  ggplot2::ggsave(paste0(stem, ".svg"), p, width = w, height = h, units = "mm",
                 device = svglite::svglite, bg = "white", limitsize = FALSE)
  ggplot2::ggsave(paste0(stem, ".png"), p, width = w, height = h, units = "mm",
                 device = ragg::agg_png, dpi = 400, bg = "white", limitsize = FALSE)
  saveRDS(p, paste0(stem, ".rds"))
}

# For nested gtables/facets measure drawn viewport positions, not unallocated
# 'null' units. The exported gtable is exactly the object measured here.
measure_drawn <- function(g, w, h) {
  grDevices::cairo_pdf(temp <- tempfile(fileext = ".pdf"), w / 25.4, h / 25.4, family = "Arial")
  on.exit({dev.off(); unlink(temp)})
  grid.newpage(); grid.draw(g); grid.force()
  ls <- grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)
  keep <- ls$type == "vpListing" & grepl("^slot-[A-Za-z0-9]+\\.|^panel(?:-[0-9]+)*\\.", ls$name, perl = TRUE)
  paths <- paste(ls$vpPath[keep], ls$name[keep], sep = "::")
  rect <- function(path) {
    bits <- strsplit(path, "::", fixed = TRUE)[[1]]
    downViewport(do.call(vpPath, as.list(bits[!bits %in% c("ROOT", "")])))
    p <- deviceLoc(unit(0, "npc"), unit(0, "npc"), valueOnly = TRUE)
    q <- deviceLoc(unit(1, "npc"), unit(1, "npc"), valueOnly = TRUE)
    upViewport(0)
    unname(72 * c(p$x, p$y, q$x, q$y))
  }
  m <- t(vapply(paths, rect, numeric(4)))
  data.table(path = paths, name = ls$name[keep],
    slot = sub("^.*?::slot-([A-Za-z0-9]+)\\..*$", "\\1", paths, perl = TRUE),
    l = m[,1], b = m[,2], r = m[,3], t = m[,4])
}

audit_geometry <- function(boxes, w, h, qa, rows = list(), cols = list(), exemptions = list()) {
  stopifnot(length(boxes) >= 2L, !anyDuplicated(names(boxes)))
  man <- list(schema_version = 1L, backend = "r-grid-patchwork-drawn",
    figure = list(width_pt = w / 25.4 * 72, height_pt = h / 25.4 * 72),
    panels = lapply(names(boxes), function(n) list(id = n, bbox_pt = as.numeric(boxes[[n]]))),
    row_groups = rows, column_groups = cols, exemptions = exemptions)
  layout <- file.path(qa, "alignment_layout.json")
  jsonlite::write_json(man, layout, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  res <- suppressWarnings(system2(AUDIT_PY, c(shQuote(file.path(SKILL, "audit_panel_alignment.py")),
    shQuote(layout), "--json-out", shQuote(file.path(qa, "alignment_audit.json")), "--strict"),
    stdout = TRUE, stderr = TRUE))
  cat(paste(res, collapse = "\n"), "\n")
  stopifnot(is.null(attr(res, "status")))
}

take_boxes <- function(d, ids) {
  stopifnot(nrow(d) == length(ids))
  setNames(lapply(seq_len(nrow(d)), function(i) unlist(d[i, .(l,b,r,t)], use.names = FALSE)), ids)
}
