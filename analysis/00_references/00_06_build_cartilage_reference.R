# =============================================================================
# 00_06_build_cartilage_reference.R
# -----------------------------------------------------------------------------
# Purpose : Build the articular-cartilage reference (Ji et al. 2019, GEO
#           GSE104782) from its UMI count matrix and the authors' cluster
#           table: a SingleR reference (LogNormalize, scale factor 1e4; author
#           cluster -> label.main; unlabelled cells dropped) and a Seurat
#           mapping reference with a stored UMAP model.
# Inputs  : <reference_downloads>/<params$reference_builds$cartilage_ji2019$counts, $labels>
# Outputs : <objects>/00_references/00_06_cartilage_ji2019_singler.rds  (SingleCellExperiment)
#           <objects>/00_references/00_06_cartilage_ji2019_mapref.rds   (Seurat)
#           <results>/00_references/00_06_cartilage_ji2019_summary.csv
# Feeds   : 02_03 annotation (cartilage_ji2019), Fig 3
# Params  : params$reference_builds$cartilage_ji2019, params$normalisation
# Runtime : ~3 min
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("R", "references.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
})

STAGE  <- "00_references"
SCRIPT <- "00_06_build_cartilage_reference"
obj_dir <- out_dir("objects", STAGE)
res_dir <- out_dir("results", STAGE)
pb <- params$reference_builds$cartilage_ji2019
prov <- "Ji et al. 2019, Ann Rheum Dis 78:100-110, PMID 30026257 (GSE104782)"

dt <- data.table::fread(file.path(paths$reference_downloads, pb$counts), sep = "\t", header = TRUE)
m <- as.matrix(dt[, -1, with = FALSE]); rownames(m) <- dt[[1]]
m <- Matrix::Matrix(m, sparse = TRUE); rm(dt)
# openxlsx: readxl segfaults on this host
lab_df <- openxlsx::read.xlsx(file.path(paths$reference_downloads, pb$labels), sheet = 1)
lab <- setNames(lab_df[[pb$label_col]], lab_df[[pb$label_cell_col]])[colnames(m)]
message(sprintf("  %d genes x %d cells, %d with an author label", nrow(m), ncol(m), sum(!is.na(lab))))

keep <- !is.na(lab)
so_norm <- NormalizeData(CreateSeuratObject(counts = m[, keep]),
                         normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
sce <- singler_reference(LayerData(so_norm, layer = "data"), lab[keep], provenance = prov)
saveRDS(sce, file.path(obj_dir, "00_06_cartilage_ji2019_singler.rds"))

so <- seurat_mapref(m, lab, provenance = prov)
saveRDS(so, file.path(obj_dir, "00_06_cartilage_ji2019_mapref.rds"))

summ <- reference_summary("cartilage_ji2019", sce, so)
print(summ)
utils::write.csv(summ, file.path(res_dir, "00_06_cartilage_ji2019_summary.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
