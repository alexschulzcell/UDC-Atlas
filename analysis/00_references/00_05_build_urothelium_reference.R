# =============================================================================
# 00_05_build_urothelium_reference.R
# -----------------------------------------------------------------------------
# Purpose : Build the adult bladder urothelium reference (Santo et al. 2025,
#           CELLxGENE) from its public download: a SingleR reference (the
#           dataset's log-normalised X as logcounts; cell_type -> label.main,
#           author_cell_type -> label.fine) and a Seurat mapping reference
#           with a stored UMAP model on approximate counts (round(expm1(X)),
#           kept sparse; CELLxGENE ships no raw counts).
# Inputs  : <reference_downloads>/<params$reference_builds$urothelium$h5ad>
# Outputs : <objects>/00_references/00_05_urothelium_singler.rds  (SingleCellExperiment)
#           <objects>/00_references/00_05_urothelium_mapref.rds   (Seurat)
#           <results>/00_references/00_05_urothelium_summary.csv
# Feeds   : 02_03 annotation (urothelium), Fig 2
# Params  : params$reference_builds$urothelium, params$normalisation
# Runtime : ~15 min
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("R", "references.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
})

STAGE  <- "00_references"
SCRIPT <- "00_05_build_urothelium_reference"
obj_dir <- out_dir("objects", STAGE)
res_dir <- out_dir("results", STAGE)
pb <- params$reference_builds$urothelium
prov <- paste("Santo et al. 2025, iScience 28:111628, PMID 39850354, DOI 10.1016/j.isci.2024.111628",
              "(Adult Bladder Urothelial Subset, CELLxGENE)")

sce_in <- read_cellxgene_h5ad(file.path(paths$reference_downloads, pb$h5ad))
cd <- SummarizedExperiment::colData(sce_in)
logx <- SummarizedExperiment::assay(sce_in, "logcounts")

sce <- singler_reference(logx, cd[[pb$label_main]], cd[[pb$label_fine]], provenance = prov)
saveRDS(sce, file.path(obj_dir, "00_05_urothelium_singler.rds"))

so <- seurat_mapref(approx_counts_sparse(logx), cd[[pb$label_main]], provenance = prov)
saveRDS(so, file.path(obj_dir, "00_05_urothelium_mapref.rds"))

summ <- reference_summary("urothelium", sce, so)
print(summ)
utils::write.csv(summ, file.path(res_dir, "00_05_urothelium_summary.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
