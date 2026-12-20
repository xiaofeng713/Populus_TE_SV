# QA helper (not part of the figure pipeline): measure, inside a single 92 mm
# panel PNG, how far the drawn content sits from the cell edges. Used to prove
# that panels placed side by side in the assembled figure share their top and
# bottom edges.
#
# usage: Rscript _qa_edges.R <png> <mode>
#   mode "axis"    : bottom = longest dark horizontal line (an x axis)
#   mode "tiles"   : bottom = last row with a wide run of non-white pixels
a <- commandArgs(TRUE)
f <- a[1]; mode <- a[2]
library(png)
img <- readPNG(f)
g <- if (length(dim(img)) == 3) (img[, , 1] + img[, , 2] + img[, , 3]) / 3 else img

ink <- apply(g < 0.97, 1, sum)          # any non-white pixel
dark <- apply(g < 0.55, 1, sum)         # near-black pixel

top <- which(ink > 0)[1]
bot_ink <- tail(which(ink > 0), 1)
wide <- which(ink > 0.35 * ncol(g))     # a row that is mostly ink = panel band
cat(sprintf("%s\n", basename(f)))
cat(sprintf("  cell: %d x %d px\n", nrow(g), ncol(g)))
cat(sprintf("  content: top=%d bottom=%d\n", top, bot_ink))

if (mode == "axis") {
  # the x axis line: a near-black row spanning most of the plot width
  cand <- which(dark > 0.25 * ncol(g))
  if (length(cand)) {
    # group consecutive rows, keep the lowest group
    grp <- cumsum(c(1, diff(cand) > 2))
    last <- cand[grp == max(grp)]
    cat(sprintf("  x-axis line rows: %d..%d  (centre %.1f)\n",
                min(last), max(last), mean(range(last))))
    cat(sprintf("  axis distance from bottom edge: %.1f px = %.2f mm\n",
                nrow(g) - mean(range(last)), (nrow(g) - mean(range(last))) / 400 * 25.4))
  }
} else {
  if (length(wide)) {
    grp <- cumsum(c(1, diff(wide) > 4))
    for (k in unique(grp)) {
      r <- wide[grp == k]
      cat(sprintf("  ink band rows %d..%d (height %d)\n", min(r), max(r), length(r)))
    }
    cat(sprintf("  lowest wide band bottom: %d  (%.2f mm above bottom edge)\n",
                max(wide), (nrow(g) - max(wide)) / 400 * 25.4))
  }
}
