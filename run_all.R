# =============================================================================
# run_all.R -- run the analysis stages in order
# -----------------------------------------------------------------------------
# Usage : Rscript run_all.R                 # all stages, then figures and tables
#         Rscript run_all.R 01_qc 02_atlas  # selected stages
#         Rscript run_all.R figures         # figure scripts only
#         Rscript run_all.R tables          # Additional file 3 only
# Every script in analysis/<stage>/ runs in file-name order (R via Rscript,
# Python via python), each in its own process, from the repository root.
# The run stops at the first failing script. A log per script is written to
# <results>/_logs/.
# =============================================================================

source(here::here("R", "setup.R"))

all_stages <- c(sort(list.dirs(here::here("analysis"), full.names = FALSE, recursive = FALSE)),
                "figures", "tables")
stages <- commandArgs(trailingOnly = TRUE)
if (!length(stages)) stages <- all_stages
stopifnot(all(stages %in% all_stages))

log_dir <- out_dir("results", "_logs")

for (st in stages) {
  dir <- if (st %in% c("figures", "tables")) here::here(st) else here::here("analysis", st)
  scripts <- sort(list.files(dir, pattern = "\\.(R|py)$", full.names = TRUE))
  for (f in scripts) {
    cmd <- if (grepl("\\.py$", f)) "python" else file.path(R.home("bin"), "Rscript")
    log <- file.path(log_dir, paste0(tools::file_path_sans_ext(basename(f)), ".log"))
    message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), basename(f)))
    status <- system2(cmd, shQuote(f), stdout = log, stderr = log)
    if (status != 0) stop("failed: ", basename(f), " (see ", log, ")")
  }
}
message("done")
