# =============================================================================
# 02_02_cluster_states.R
# -----------------------------------------------------------------------------
# Purpose : Cluster the atlas in the Harmony (donor) space across a resolution
#           sweep, describe every cluster at the working resolution (size,
#           condition and donor composition, QC metrics, cell cycle, doublet
#           score), find markers, and flag clusters whose identity is driven by
#           low quality rather than biology.
# Inputs  : <objects>/02_atlas/02_01_atlas_reduced.rds
#           <results>/01_qc/01_03_cell_doublets.csv.gz
# Outputs : <objects>/02_atlas/02_02_atlas_clustered.rds
#           <results>/02_atlas/02_02_resolution_sweep.csv
#           <results>/02_atlas/02_02_cluster_summary.csv
#           <results>/02_atlas/02_02_cluster_markers.csv.gz
#           <results>/02_atlas/02_02_cell_clusters.csv.gz
# Feeds   : Fig 1, Fig S2 (resolution sweep, cluster QC)
# Params  : params$clustering
# Runtime : ~10 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(presto)
})

STAGE  <- "02_atlas"
SCRIPT <- "02_02_cluster_states"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
pc <- params$clustering

atlas <- readRDS(file.path(obj_dir, "02_01_atlas_reduced.rds"))
dims  <- seq_len(params$normalisation$n_pcs)
red   <- params$integration$use

# --- 1. Resolution sweep -----------------------------------------------------

atlas <- FindNeighbors(atlas, reduction = red, dims = dims, verbose = FALSE)
for (r in pc$resolution_sweep) {
  atlas <- FindClusters(atlas, resolution = r, algorithm = 1,
                        random.seed = params$seed, verbose = FALSE)
  atlas[[paste0("res_", r)]] <- atlas$seurat_clusters
}
res_cols <- paste0("res_", pc$resolution_sweep)
sweep <- data.frame(
  resolution = pc$resolution_sweep,
  n_clusters = vapply(res_cols, function(k) length(unique(atlas[[k]][, 1])), 1L),
  ari_vs_previous = c(NA, vapply(seq_along(res_cols)[-1], function(i)
    bluster::pairwiseRand(atlas[[res_cols[i]]][, 1], atlas[[res_cols[i - 1]]][, 1],
                          mode = "index"), 1)))
print(sweep, digits = 3)

atlas$cluster <- factor(atlas[[paste0("res_", pc$resolution)]][, 1])
Idents(atlas) <- "cluster"

# --- 2. Markers --------------------------------------------------------------

# matrix interface: presto's Seurat method uses the removed `slot` argument
mk <- presto::wilcoxauc(LayerData(atlas, layer = "data"), atlas$cluster)
mk <- mk[mk$logFC > 0, ]
mk$specific <- mk$auc >= pc$markers$min_auc & mk$logFC >= pc$markers$min_logfc &
               mk$pct_in >= pc$markers$min_pct_in
mk <- mk[order(mk$group, -mk$auc), ]

# --- 3. Cluster summary ------------------------------------------------------

dbl <- data.table::fread(file.path(paths$results, "01_qc", "01_03_cell_doublets.csv.gz"),
                         data.table = FALSE)
atlas$doublet_score <- dbl$doublet_score[match(colnames(atlas), dbl$barcode)]

md <- atlas[[]]
lib_med_genes <- tapply(md$nFeature_RNA, md$library, stats::median)
md$rel_genes <- md$nFeature_RNA / lib_med_genes[md$library]

# donor composition corrected for donor totals within each condition:
# weight = 1 / (cells of that donor in that condition)
w <- 1 / ave(rep(1, nrow(md)), md$donor, md$condition, FUN = length)
donors <- sort(unique(md$donor))
norm_entropy <- function(p) { p <- p[p > 0] / sum(p); -sum(p * log(p)) / log(length(donors)) }

summ <- do.call(rbind, lapply(split(seq_len(nrow(md)), md$cluster), function(ix) {
  d <- md[ix, ]
  cond <- prop.table(table(factor(d$condition, levels = names(PAL_CONDITION))))
  don_w <- tapply(w[ix], factor(d$donor, levels = donors), sum)
  don_w[is.na(don_w)] <- 0
  top <- head(mk$feature[mk$group == d$cluster[1] & mk$specific], 8)
  data.frame(
    cluster = d$cluster[1], n_cells = nrow(d),
    main_condition = names(which.max(cond)),
    frac_undiff = cond[["undiff"]], frac_chondro = cond[["chondro"]], frac_osteo = cond[["osteo"]],
    donor_entropy = norm_entropy(don_w),
    median_rel_genes = stats::median(d$rel_genes),
    median_umi = stats::median(d$nCount_RNA),
    median_pct_mt = stats::median(d$percent_mt),
    median_doublet_score = stats::median(d$doublet_score),
    frac_cycling = mean(d$Phase != "G1"),
    n_specific_markers = sum(mk$group == d$cluster[1] & mk$specific),
    top_markers = paste(top, collapse = ", "),
    t(setNames(sapply(donors, function(x) mean(d$donor == x)), paste0("frac_", donors))))
}))
summ$flag_low_quality <- summ$median_rel_genes < pc$low_quality_flag$rel_genes_below |
                         summ$n_specific_markers < pc$low_quality_flag$min_specific_markers
summ <- summ[order(as.integer(as.character(summ$cluster))), ]

# --- 4. Write ----------------------------------------------------------------

saveRDS(atlas, file.path(obj_dir, "02_02_atlas_clustered.rds"))
utils::write.csv(sweep, file.path(res_dir, "02_02_resolution_sweep.csv"), row.names = FALSE)
utils::write.csv(summ, file.path(res_dir, "02_02_cluster_summary.csv"), row.names = FALSE)
data.table::fwrite(mk[mk$auc >= 0.6, ], file.path(res_dir, "02_02_cluster_markers.csv.gz"))
data.table::fwrite(data.frame(barcode = colnames(atlas), md[, c("cluster", res_cols)]),
                   file.path(res_dir, "02_02_cell_clusters.csv.gz"))
sessionInfo_to_log(STAGE, SCRIPT)
