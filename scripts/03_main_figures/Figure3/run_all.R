# Figure 3 - reproduce every panel in its own R process and write a run log
#
# Why a driver: each panel is an independent script, and a single R session
# would leak objects between them. This runs them as separate processes, fixes
# the three paths explicitly (common.R, the data directory and the output
# directory) so a stale script outside the package cannot be picked up, and
# records for every panel: the exact command, exit status, console output,
# warnings and the package versions actually loaded.
#
# Usage (from anywhere):
#   Rscript run_all.R                 # paths inferred from this file's location
#   FIG3_PKG=... FIG3_OUT=... Rscript run_all.R
#
# Inference: scripts live in <root>/scripts (working figure directory) or in
# <package>/code (review package). The data directory defaults to
# <root>/data_mirror when that exists, otherwise to the Codex v003 mirror.

args_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
HERE <- if (length(args_file)) {
  dirname(normalizePath(sub("^--file=", "", args_file[1])))
} else {
  normalizePath(getwd())
}
ROOT <- dirname(HERE)

PKG <- Sys.getenv("FIG3_PKG", "")
if (!nzchar(PKG)) {
  cand <- file.path(ROOT, "data_mirror")
  PKG <- if (dir.exists(cand)) cand else "A:/Populus_TE/09_Analysis_Results/TE_SV_DS/Codex_v003/pkg_ascii"
}
OUT <- Sys.getenv("FIG3_OUT", ROOT)

# children inherit these; every script therefore reads the package's own
# common.R and data directory, never a stale copy elsewhere on disk
Sys.setenv(FIG3_SCRIPTS = file.path(HERE, "common.R"), FIG3_PKG = PKG, FIG3_OUT = OUT)

SCRIPTS <- c("panel_A_landscape.R", "panel_B_class_measures.R",
             "panel_C_by_svtype.R", "panel_D_te_group.R", "panel_E_material.R",
             "panel_F_breakpoint.R", "panel_G_cases.R", "compose_figure.R")

LOGDIR <- file.path(OUT, "logs")
dir.create(LOGDIR, showWarnings = FALSE, recursive = TRUE)
LOG <- file.path(LOGDIR, format(Sys.time(), "run_%Y%m%d_%H%M%S.log"))

RSCRIPT <- file.path(R.home("bin"), "Rscript")

con <- file(LOG, open = "wt")
say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  writeLines(txt, con)
}

say("# Figure 3 reproduction log")
say("started:        ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
say("script dir:     ", HERE)
say("FIG3_SCRIPTS:   ", file.path(HERE, "common.R"))
say("FIG3_PKG:       ", PKG)
say("FIG3_OUT:       ", OUT)
say("Rscript:        ", RSCRIPT)
say("")

run_capture <- function(script_path) {
  # redirect to files: capturing through a pipe on this Windows build returns
  # only stderr, which silently loses every cat() line of the panel scripts
  t_out <- tempfile(fileext = ".out")
  t_err <- tempfile(fileext = ".err")
  st <- system2(RSCRIPT, shQuote(script_path), stdout = t_out, stderr = t_err)
  rd <- function(f) if (file.exists(f)) readLines(f, warn = FALSE) else character(0)
  txt <- c(rd(t_out), rd(t_err))
  unlink(c(t_out, t_err))
  list(status = st, text = txt)
}

status <- integer(0)
for (s in SCRIPTS) {
  f <- file.path(HERE, s)
  say("== ", s, " ==")
  say("cmd: ", RSCRIPT, " ", f)
  r <- run_capture(f)
  status[s] <- r$status
  say("exit status: ", r$status)
  txt <- r$text[!grepl("^Setting LC_|^During startup|^[0-9]+: Setting LC_", r$text)]
  txt <- trimws(txt, "right")
  if (length(txt)) say(paste(txt, collapse = "\n"))
  say("")
}

# package versions actually used: load the same set the panels load, so that
# sessionInfo() below reports them (the child processes use this same install)
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(scales); library(ragg); library(cowplot); library(png)
})
say("== sessionInfo() ==")
say(paste(capture.output(sessionInfo()), collapse = "\n"))
say("")

say("finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
say("exit status by script: ", paste(names(status), status, sep = "=", collapse = ", "))
close(con)

if (any(status != 0L)) quit(status = 1L)
