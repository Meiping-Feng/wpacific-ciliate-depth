# =============================================================================
#  run_all.R -- reproduce the main-text figures (Figs. 2-7), Figs. S1-S7, the
#  supplementary tables S1-S4 and Fig. 7 additional statistics in one call.
#  (Figure scripts run in file-name order; TableS_all.R runs last.)
#
#  Each figure script runs in its own R process, exactly as when it is run on
#  its own, so random-number streams and results are identical.
#  Output: figures/ (PDF + PNG); one log per figure in figures/logs/.
#
#  Run from anywhere inside the repository:
#    Rscript Code/run_all.R
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
figs <- sort(list.files(here::here("Code"), pattern = "^FigS?[0-9].*\\.R$", full.names = TRUE))
scripts <- c(figs, here::here("Code", "TableS_all.R"))
log_dir <- here::here("figures", "logs")
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")

for (s in scripts) {
  t0  <- Sys.time()
  log <- file.path(log_dir, sub("\\.R$", ".log", basename(s)))
  rc  <- system2(rscript, shQuote(s), stdout = log, stderr = log)
  message(sprintf("%-28s %s  %4.0f s", basename(s), if (rc == 0) "ok    " else "FAILED",
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (rc != 0) stop("failed: ", basename(s), "; see ", log)
}
message("All figures written to ", here::here("figures"))
