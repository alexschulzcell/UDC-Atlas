# =============================================================================
# 01_03_flag_doublets.R
# -----------------------------------------------------------------------------
# Purpose : Flag heterotypic doublets with scDblFinder, once per library (one
#           GEM well), with doublets simulated within each sample: with OCM
#           each sample occupies its own quarter of the GEMs, so its multiplets
#           are same-sample. Expected rate per sample from the 10x user guide
#           (CG000768; params$qc$doublets). Flags only, no removal.
# Inputs  : <objects>/01_qc/01_01_{atlas,col2a1}_unfiltered.rds (raw counts)
# Outputs : <results>/01_qc/01_03_cell_doublets.csv.gz     (per-cell score/class)
#           <results>/01_qc/01_03_doublets_per_sample.csv  (expected vs. called)
# Feeds   : Fig S1 (doublet rates), input to 01_04
# Params  : params$qc$doublets
# Runtime : ~10 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(scDblFinder)
  library(SingleCellExperiment)
  library(BiocParallel)
})

STAGE  <- "01_qc"
SCRIPT <- "01_03_flag_doublets"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
p <- params$qc$doublets

objs <- list(atlas  = readRDS(file.path(obj_dir, "01_01_atlas_unfiltered.rds")),
             col2a1 = readRDS(file.path(obj_dir, "01_01_col2a1_unfiltered.rds")))
objs <- lapply(objs, JoinLayers)

calls <- list()
for (cohort in names(objs)) {
  o <- objs[[cohort]]
  for (lib in unique(o$library)) {
    cells <- colnames(o)[o$library == lib]
    sce <- SingleCellExperiment(list(counts = LayerData(o, layer = "counts")[, cells]))
    n <- length(cells)
    smp <- o$sample_id[cells]
    set.seed(params$seed)
    sce <- scDblFinder(sce, samples = smp, dbr.per1k = p$rate_per_1000_per_sample,
                       verbose = FALSE, BPPARAM = BiocParallel::SerialParam(RNGseed = params$seed))
    dbr <- p$rate_per_1000_per_sample * as.vector(table(smp)[smp]) / 1000   # per cell: its sample's rate
    message(sprintf("  %-14s %6s cells | called %.2f%%",
                    lib, fmt_n(n), 100 * mean(sce$scDblFinder.class == "doublet")))
    calls[[lib]] <- data.frame(barcode = cells, library = lib,
                               sample_id = o$sample_id[cells],
                               doublet_score = sce$scDblFinder.score,
                               doublet_class = as.character(sce$scDblFinder.class),
                               expected_rate = dbr)
    rm(sce); invisible(gc())
  }
}

cell_dbl <- do.call(rbind, calls)
per_sample <- do.call(rbind, lapply(split(cell_dbl, cell_dbl$sample_id), function(d) data.frame(
  sample_id = d$sample_id[1], library = d$library[1], n_cells = nrow(d),
  expected_rate = d$expected_rate[1],
  called_rate = mean(d$doublet_class == "doublet"),
  n_doublets = sum(d$doublet_class == "doublet"))))

data.table::fwrite(cell_dbl, file.path(res_dir, "01_03_cell_doublets.csv.gz"))
utils::write.csv(per_sample, file.path(res_dir, "01_03_doublets_per_sample.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
