# Shared setup: sourced at the top of every analysis script.
# Loads parameters and paths, sets the seed, and provides path helpers.

suppressPackageStartupMessages({
  library(yaml)
  library(here)
})

params <- yaml::read_yaml(here::here("config", "params.yaml"))

.paths_file <- here::here("config", "paths.yaml")
if (!file.exists(.paths_file)) {
  stop("config/paths.yaml not found. Copy config/paths.example.yaml and adjust it.")
}
.paths_raw <- yaml::read_yaml(.paths_file)
paths <- lapply(.paths_raw, function(p) {
  if (is.null(p)) return(NULL)
  if (grepl("^([A-Za-z]:|/)", p)) normalizePath(p, mustWork = FALSE)
  else normalizePath(here::here(p), mustWork = FALSE)
})

set.seed(params$seed)

source(here::here("R", "io.R"))
source(here::here("R", "analysis.R"))
source(here::here("R", "label_check.R"))
source(here::here("R", "theme_pub.R"))

# Output location for one stage, e.g. out_dir("results", "01_qc")
out_dir <- function(kind = c("results", "objects"), stage) {
  kind <- match.arg(kind)
  d <- file.path(paths[[kind]], stage)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# Write sessionInfo next to a stage's results
sessionInfo_to_log <- function(stage = NULL, script = NULL) {
  if (is.null(stage) || is.null(script)) return(invisible(NULL))
  f <- file.path(out_dir("results", stage), paste0(script, "_sessionInfo.txt"))
  writeLines(capture.output(sessionInfo()), f)
  invisible(f)
}
