# =============================================================================
# 00_07_build_bone_marrow_reference.R
# -----------------------------------------------------------------------------
# Purpose : Build the bone-marrow stromal reference (Bandyopadhyay et al. 2024,
#           GEO GSE253355, MSC subset as a pre-labelled Seurat object): a
#           SingleR reference (the object's log-normalised data; authors'
#           cluster_anno -> label.main, empty levels dropped) and a Seurat
#           mapping reference with a stored UMAP model (from the counts).
# Inputs  : <reference_downloads>/<params$reference_builds$bone_marrow_msc$rds>
# Outputs : <objects>/00_references/00_07_bone_marrow_msc_singler.rds  (SingleCellExperiment)
#           <objects>/00_references/00_07_bone_marrow_msc_mapref.rds   (Seurat)
#           <results>/00_references/00_07_bone_marrow_msc_summary.csv
# Feeds   : 02_03 annotation (bone_marrow_msc), Fig 4
# Params  : params$reference_builds$bone_marrow_msc, params$normalisation
# Runtime : ~10 min
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("R", "references.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
})

STAGE  <- "00_references"
SCRIPT <- "00_07_build_bone_marrow_reference"
obj_dir <- out_dir("objects", STAGE)
res_dir <- out_dir("results", STAGE)
pb <- params$reference_builds$bone_marrow_msc
prov <- "Bandyopadhyay et al. 2024, Cell 187:3120-3140, PMID 38714197 (GSE253355 MSC subset)"

obj <- readRDS(file.path(paths$reference_downloads, pb$rds))
DefaultAssay(obj) <- "RNA"
lab <- as.character(droplevels(as.factor(obj@meta.data[[pb$label_col]])))

sce <- singler_reference(LayerData(obj, assay = "RNA", layer = "data"), lab, provenance = prov)
saveRDS(sce, file.path(obj_dir, "00_07_bone_marrow_msc_singler.rds"))

counts <- LayerData(obj, assay = "RNA", layer = "counts")
rm(obj); invisible(gc())
so <- seurat_mapref(counts, lab, provenance = prov)
saveRDS(so, file.path(obj_dir, "00_07_bone_marrow_msc_mapref.rds"))

summ <- reference_summary("bone_marrow_msc", sce, so)
print(summ)
utils::write.csv(summ, file.path(res_dir, "00_07_bone_marrow_msc_summary.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
