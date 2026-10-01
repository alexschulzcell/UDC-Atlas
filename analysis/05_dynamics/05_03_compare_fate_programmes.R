# =============================================================================
# 05_03_compare_fate_programmes.R
# -----------------------------------------------------------------------------
# Purpose : Descriptive correspondence between fates across conditions within
#           each donor: Spearman correlation of pseudobulk profiles (donor x
#           fate, logCPM on the atlas HVGs) between every undifferentiated fate
#           and every induced fate of the same donor. This describes which
#           programmes resemble each other; it is not lineage evidence.
# Inputs  : <objects>/01_qc/01_06_atlas_clean.rds
#           <results>/02_atlas/02_07_cell_fates.csv.gz
#           <results>/02_atlas/02_01_hvg.csv
# Outputs : <results>/05_dynamics/05_03_fate_correspondence.csv
# Feeds   : Fig 5
# Params  : params$dynamics$correspondence_min_cells
# Runtime : ~3 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(edgeR)
})

STAGE  <- "05_dynamics"
SCRIPT <- "05_03_compare_fate_programmes"
res_dir <- out_dir("results", STAGE)
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
fate_class <- vapply(cfg$fates, `[[`, "", "class")

fates <- data.table::fread(file.path(paths$results, "02_atlas", "02_07_cell_fates.csv.gz"),
                           data.table = FALSE)
fates <- fates[fate_class[fates$fate] == "fate", ]
hvg <- utils::read.csv(file.path(paths$results, "02_atlas", "02_01_hvg.csv"))$gene

atlas <- readRDS(file.path(paths$objects, "01_qc", "01_06_atlas_clean.rds"))
cnt <- LayerData(atlas, layer = "counts")[intersect(hvg, rownames(atlas)), fates$barcode]
rm(atlas); invisible(gc())

unit <- paste(fates$donor, fates$condition, fates$fate, sep = "|")
n_unit <- table(unit)
ok <- names(n_unit)[n_unit >= params$dynamics$correspondence_min_cells]
pb <- sapply(ok, function(u) Matrix::rowSums(cnt[, unit == u, drop = FALSE]))
lc <- cpm(pb, log = TRUE, prior.count = 2)
meta <- data.frame(unit = ok, do.call(rbind, strsplit(ok, "|", fixed = TRUE)))
names(meta)[2:4] <- c("donor", "condition", "fate")
meta$n_cells <- as.integer(n_unit[ok])

rows <- list()
for (dn in unique(meta$donor)) {
  u <- meta[meta$donor == dn & meta$condition == "undiff", ]
  ind <- meta[meta$donor == dn & meta$condition != "undiff", ]
  if (!nrow(u) || !nrow(ind)) next
  r <- stats::cor(lc[, u$unit, drop = FALSE], lc[, ind$unit, drop = FALSE], method = "spearman")
  rows[[dn]] <- data.frame(donor = dn,
                           undiff_fate = rep(u$fate, times = nrow(ind)),
                           undiff_n = rep(u$n_cells, times = nrow(ind)),
                           induced_condition = rep(ind$condition, each = nrow(u)),
                           induced_fate = rep(ind$fate, each = nrow(u)),
                           induced_n = rep(ind$n_cells, each = nrow(u)),
                           spearman = as.vector(r))
}
corr <- do.call(rbind, rows)
# rank within each induced fate and donor: which undiff fate is most similar?
corr$rank_for_induced <- ave(-corr$spearman, corr$donor, corr$induced_condition, corr$induced_fate,
                             FUN = rank)

utils::write.csv(corr, file.path(res_dir, "05_03_fate_correspondence.csv"), row.names = FALSE)
message(sprintf("  %d donor x fate units (>= %d cells); %d comparisons", nrow(meta),
                params$dynamics$correspondence_min_cells, nrow(corr)))
sessionInfo_to_log(STAGE, SCRIPT)
