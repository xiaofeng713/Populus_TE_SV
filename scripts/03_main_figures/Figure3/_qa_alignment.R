# QA helper (not part of the figure pipeline): measure panel frames in the
# assembled PNG by scanning for long vertical dark runs. Used to prove that
# side-by-side panels share the same top/bottom edges.
#
# usage: Rscript _qa_alignment.R <png> <y0> <y1> <x0> <x1> [label]
a <- commandArgs(TRUE)
f <- a[1]; y0 <- as.integer(a[2]); y1 <- as.integer(a[3])
x0 <- as.integer(a[4]); x1 <- as.integer(a[5])
lab <- if (length(a) >= 6) a[6] else "band"

library(png)
img <- readPNG(f)
if (length(dim(img)) == 3) img <- (img[, , 1] + img[, , 2] + img[, , 3]) / 3
sub <- img[y0:y1, x0:x1]
dark <- sub < 0.55

# for every column, longest consecutive dark run and where it starts
runs <- function(v) {
  r <- rle(v)
  if (!any(r$values)) return(c(len = 0L, start = NA_integer_, end = NA_integer_))
  i <- which.max(ifelse(r$values, r$lengths, 0))
  st <- sum(r$lengths[seq_len(i - 1)]) + 1L
  c(len = r$lengths[i], start = st, end = st + r$lengths[i] - 1L)
}
m <- t(vapply(seq_len(ncol(dark)), function(j) runs(dark[, j]), numeric(3)))

# keep only frame-like columns: vertical run covering most of the band
keep <- m[, "len"] > 0.5 * nrow(dark)
cat(sprintf("[%s] band y=%d..%d x=%d..%d  (%d rows x %d cols)\n",
            lab, y0, y1, x0, x1, nrow(dark), ncol(dark)))
cat(sprintf("frame columns: %d\n", sum(keep)))
if (!any(keep)) quit(status = 0)

idx <- which(keep)
grp <- cumsum(c(1, diff(idx) > 3))
for (g in unique(grp)) {
  j <- idx[grp == g]
  jj <- j[which.max(m[j, "len"])]
  cat(sprintf("  x=%4d..%4d  axis x=%4d  y=%4d..%4d  len=%4d\n",
              min(j) + x0 - 1, max(j) + x0 - 1, jj + x0 - 1,
              m[jj, "start"] + y0 - 1, m[jj, "end"] + y0 - 1, m[jj, "len"]))
}
