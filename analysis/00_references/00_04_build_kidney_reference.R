# =============================================================================
# 00_04_build_kidney_reference.R
# -----------------------------------------------------------------------------
# Purpose : Build the KPMP kidney reference (Lake et al. 2023, CELLxGENE) from
#           its public download: a SingleR reference (the dataset's
#           log-normalised X as logcounts; cell_type -> label.main,
#           author_cell_type -> label.fine) and a Seurat mapping reference
#           with a stored UMAP model. CELLxGENE ships no raw counts, so the
#           mapping reference runs on approximate counts (round(expm1(X)),
#           kept sparse); SingleR uses X directly.
# Inputs  : <reference_downloads>/<params$reference_builds$kidney$h5ad>
# Outputs : <objects>/00_references/00_04_kidney_singler.rds  (SingleCellExperiment)
#           <objects>/00_references/00_04_kidney_mapref.rds   (Seurat)
#           <results>/00_references/00_04_kidney_summary.csv
# Feeds   : 02_03 annotation (kidney), Fig 2
# Params  : params$reference_builds$kidney, params$normalisation
# Runtime : ~10 min
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("R", "references.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
})

STAGE  <- "00_references"
SCRIPT <- "00_04_build_kidney_reference"
obj_dir <- out_dir("objects", STAGE)
res_dir <- out_dir("results", STAGE)
pb <- params$reference_builds$kidney
prov <- "Lake et al. 2023, Nature 619:585-594, PMID 37468583 (KPMP, CELLxGENE)"

sce_in <- read_cellxgene_h5ad(file.path(paths$reference_downloads, pb$h5ad))
cd <- SummarizedExperiment::colData(sce_in)
logx <- SummarizedExperiment::assay(sce_in, "logcounts")

sce <- singler_reference(logx, cd[[pb$label_main]], cd[[pb$label_fine]], provenance = prov)
saveRDS(sce, file.path(obj_dir, "00_04_kidney_singler.rds"))

so <- seurat_mapref(approx_counts_sparse(logx), cd[[pb$label_main]], provenance = prov)
saveRDS(so, file.path(obj_dir, "00_04_kidney_mapref.rds"))

summ <- reference_summary("kidney", sce, so)
print(summ)
utils::write.csv(summ, file.path(res_dir, "00_04_kidney_summary.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
