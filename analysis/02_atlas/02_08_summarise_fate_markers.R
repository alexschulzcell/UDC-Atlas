# =============================================================================
# 02_08_summarise_fate_markers.R
# -----------------------------------------------------------------------------
# Purpose : Summarise the curated marker genes of every fate
#           (config/state_names.yaml) per fate at the cell level: % of cells
#           expressing and mean log-normalised expression, pooled over the
#           conditions in which the fate occurs, and per fate x condition.
#           Input for the fate dot plots; no tests.
# Inputs  : <objects>/02_atlas/02_02_atlas_clustered.rds
#           <results>/02_atlas/02_07_cell_fates.csv.gz
#           config/state_names.yaml
# Outputs : <results>/02_atlas/02_08_fate_marker_expression.csv  (fate x gene [x condition])
# Feeds   : Fig 1 (fate markers)
# Params  : -
# Runtime : ~3 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "02_atlas"
SCRIPT <- "02_08_summarise_fate_markers"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)

cfg   <- yaml::read_yaml(here::here("config", "state_names.yaml"))
fates <- data.table::fread(file.path(res_dir, "02_07_cell_fates.csv.gz"), data.table = FALSE)
atlas <- readRDS(file.path(obj_dir, "02_02_atlas_clustered.rds"))
atlas <- DietSeurat(atlas, layers = "data", dimreducs = NULL, graphs = NULL)

genes <- unique(unlist(lapply(cfg$fates, `[[`, "markers")))
genes <- intersect(genes, rownames(atlas))
fates <- fates[fates$barcode %in% colnames(atlas), ]
x <- LayerData(atlas, layer = "data")[genes, fates$barcode, drop = FALSE]
rm(atlas); invisible(gc())

summarise <- function(idx_list, keys) {
  do.call(rbind, lapply(seq_along(idx_list), function(i) {
    xi <- x[, idx_list[[i]], drop = FALSE]
    data.frame(keys[i, , drop = FALSE], gene = genes, n_cells = ncol(xi),
               pct_expressing = 100 * Matrix::rowMeans(xi > 0),
               mean_expression = Matrix::rowMeans(xi), row.names = NULL)
  }))
}
by_fate <- split(seq_len(nrow(fates)), fates$fate)
pooled <- summarise(by_fate, data.frame(fate = names(by_fate), condition = "all"))
fc <- split(seq_len(nrow(fates)), interaction(fates$fate, fates$condition, sep = "|", drop = TRUE))
keys <- do.call(rbind, strsplit(names(fc), "|", fixed = TRUE))
per_cond <- summarise(fc, data.frame(fate = keys[, 1], condition = keys[, 2]))
out <- rbind(pooled, per_cond)
out$is_fate_marker <- mapply(function(f, g) g %in% unlist(cfg$fates[[f]]$markers), out$fate, out$gene)

utils::write.csv(out, file.path(res_dir, "02_08_fate_marker_expression.csv"), row.names = FALSE)
message(sprintf("  %d genes x %d fates", length(genes), length(by_fate)))
sessionInfo_to_log(STAGE, SCRIPT)
