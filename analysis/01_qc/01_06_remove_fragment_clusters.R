# =============================================================================
# 01_06_remove_fragment_clusters.R
# -----------------------------------------------------------------------------
# Purpose : Remove clusters of cell fragments that pass the per-cell filters:
#           clusters whose top markers are dominated by ribosomal /
#           mitochondrial / housekeeping genes AND whose cells carry less than
#           half of the library's median gene count. Clustering is done per
#           library (one GEM well), on the filtered cells. Clusters that are
#           merely lower in RNA but share their markers with a well-captured
#           state are kept (they are the same biology).
# Inputs  : <objects>/01_qc/01_05_{atlas,col2a1}_filtered.rds
# Outputs : <objects>/01_qc/01_06_{atlas,col2a1}_clean.rds
#           <results>/01_qc/01_06_fragment_clusters.csv   (all clusters, rule values)
#           <results>/01_qc/01_06_cell_fragment_flag.csv.gz
# Feeds   : stage 02 (cells removed: Fig S1b legend)
# Params  : params$qc$fragments
# Runtime : ~6 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(presto)
})

STAGE  <- "01_qc"
SCRIPT <- "01_06_remove_fragment_clusters"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
p <- params$qc$fragments

cluster_library <- function(o) {
  o <- NormalizeData(o, verbose = FALSE)
  o <- FindVariableFeatures(o, nfeatures = params$normalisation$n_hvg, verbose = FALSE)
  o <- ScaleData(o, verbose = FALSE)
  o <- RunPCA(o, npcs = p$n_pcs, seed.use = params$seed, verbose = FALSE)
  o <- FindNeighbors(o, dims = seq_len(p$n_pcs), verbose = FALSE)
  o <- FindClusters(o, resolution = p$cluster_resolution, random.seed = params$seed,
                    verbose = FALSE)
  o
}

clusters <- list(); flags <- list()
for (cohort in c("atlas", "col2a1")) {
  obj <- readRDS(file.path(obj_dir, sprintf("01_05_%s_filtered.rds", cohort)))
  drop <- character(0)
  for (lib in unique(obj$library)) {
    o <- cluster_library(subset(obj, subset = library == lib))
    mk <- presto::wilcoxauc(LayerData(o, layer = "data"), o$seurat_clusters)
    mk <- mk[mk$logFC > 0, ]
    lib_med <- stats::median(o$nFeature_RNA)
    tab <- do.call(rbind, lapply(split(mk, mk$group), function(d) {
      top <- head(d$feature[order(-d$auc)], p$top_markers)
      cells <- colnames(o)[o$seurat_clusters == d$group[1]]
      data.frame(library = lib, cluster = d$group[1], n_cells = length(cells),
                 frac_rp_mt_markers = mean(grepl(p$rp_mt_pattern, top)),
                 rel_genes = stats::median(o$nFeature_RNA[cells]) / lib_med,
                 top_markers = paste(head(top, 8), collapse = ", "))
    }))
    tab$fragment <- tab$frac_rp_mt_markers >= p$min_frac_rp_mt_markers &
                    tab$rel_genes < p$max_rel_genes
    bad <- colnames(o)[o$seurat_clusters %in% tab$cluster[tab$fragment]]
    drop <- c(drop, bad)
    message(sprintf("  %-14s %2d clusters, %d fragment cluster(s), %s cells removed",
                    lib, nrow(tab), sum(tab$fragment), fmt_n(length(bad))))
    clusters[[lib]] <- tab
    flags[[lib]] <- data.frame(barcode = colnames(o), library = lib,
                               sample_id = o$sample_id,
                               fragment = colnames(o) %in% bad)
    rm(o); invisible(gc())
  }
  clean <- subset(obj, cells = setdiff(colnames(obj), drop))
  saveRDS(clean, file.path(obj_dir, sprintf("01_06_%s_clean.rds", cohort)))
  message(sprintf("  %-7s %s -> %s cells", cohort, fmt_n(ncol(obj)), fmt_n(ncol(clean))))
}

utils::write.csv(do.call(rbind, clusters), file.path(res_dir, "01_06_fragment_clusters.csv"),
                 row.names = FALSE)
data.table::fwrite(do.call(rbind, flags), file.path(res_dir, "01_06_cell_fragment_flag.csv.gz"))
sessionInfo_to_log(STAGE, SCRIPT)
