# =============================================================================
# 00_03_build_limb_reference.R
# -----------------------------------------------------------------------------
# Purpose : Build the two reference objects from the limb-atlas subset
#           (00_02): a SingleR reference (logcounts + author labels + a coarse
#           lineage grouping) and a Seurat mapping reference with a stored UMAP
#           model (same recipe as the other mapping references: LogNormalize,
#           2000 HVGs, 30 PCs, RunUMAP return.model = TRUE).
# Inputs  : <objects>/00_references/00_02_limb/{counts.mtx, genes.csv, cells.csv}
# Outputs : <objects>/00_references/00_03_limb_singler.rds  (SingleCellExperiment)
#           <objects>/00_references/00_03_limb_mapref.rds   (Seurat)
# Feeds   : 02_03 annotation
# Params  : params$external_references$limb_zhang2023, params$annotation
# Runtime : ~5 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(SingleCellExperiment)
})

STAGE  <- "00_references"
SCRIPT <- "00_03_build_limb_reference"
obj_dir <- out_dir("objects", STAGE)
src <- file.path(obj_dir, "00_02_limb")
groups <- params$annotation$references$limb_zhang2023$coarse_groups

counts <- as(Matrix::readMM(file.path(src, "counts.mtx")), "CsparseMatrix")
genes  <- utils::read.csv(file.path(src, "genes.csv"))
cells  <- utils::read.csv(file.path(src, "cells.csv"), check.names = FALSE)
rownames(counts) <- make.unique(genes$gene)
colnames(counts) <- cells$cell

coarse <- stats::setNames(rep(names(groups), lengths(groups)), unlist(groups))
stopifnot(all(cells$celltype %in% names(coarse)))

so <- CreateSeuratObject(counts, min.cells = 0, min.features = 0)
so$label.main   <- cells$celltype
so$label.coarse <- unname(coarse[cells$celltype])
so$stage  <- cells$adj_stage
so$region <- cells$region

so <- NormalizeData(so, verbose = FALSE)
so <- FindVariableFeatures(so, nfeatures = params$normalisation$n_hvg, verbose = FALSE)
so <- ScaleData(so, verbose = FALSE)
so <- RunPCA(so, npcs = params$normalisation$n_pcs, seed.use = params$seed, verbose = FALSE)
so <- RunUMAP(so, dims = seq_len(params$normalisation$n_pcs), return.model = TRUE,
              seed.use = params$seed, verbose = FALSE)
so@misc$provenance <- "Human embryonic limb atlas, doi:10.1038/s41586-023-06806-x; subset by 00_02"

sce <- SingleCellExperiment(list(logcounts = LayerData(so, layer = "data")),
                            colData = S4Vectors::DataFrame(label.main = so$label.main,
                                                           label.coarse = so$label.coarse))

saveRDS(sce, file.path(obj_dir, "00_03_limb_singler.rds"))
so <- DietSeurat(so, layers = c("counts", "data", "scale.data"), dimreducs = c("pca", "umap"))
saveRDS(so, file.path(obj_dir, "00_03_limb_mapref.rds"))
message(sprintf("  limb reference: %s cells, %d labels, %d coarse groups",
                fmt_n(ncol(so)), length(unique(so$label.main)), length(unique(so$label.coarse))))
sessionInfo_to_log(STAGE, SCRIPT)
