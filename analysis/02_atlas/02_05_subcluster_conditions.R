# =============================================================================
# 02_05_subcluster_conditions.R
# -----------------------------------------------------------------------------
# Purpose : Define cell states within each condition. Each condition is one
#           library, so states found here are free of the condition/library
#           confound. Per condition: HVGs without genotype genes, PCA, Harmony
#           on donor, UMAP, and Louvain clustering over a resolution sweep with
#           subsampling stability for every cluster. The resolution itself is
#           chosen in 02_06 from the stability table.
# Inputs  : <objects>/02_atlas/02_02_atlas_clustered.rds
# Outputs : <objects>/02_atlas/02_05_<condition>_states.rds
#           <results>/02_atlas/02_05_cell_clusters_sweep.csv.gz (all resolutions, condition UMAP)
#           <results>/02_atlas/02_05_stability_sweep.csv       (per condition x resolution x cluster)
# Feeds   : Fig 1 (states), Fig 2-4, Fig S (stability)
# Params  : params$states, params$normalisation, params$integration
# Runtime : ~30 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
})

STAGE  <- "02_atlas"
SCRIPT <- "02_05_subcluster_conditions"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
ps <- params$states; pn <- params$normalisation
dims <- seq_len(pn$n_pcs)

atlas <- readRDS(file.path(obj_dir, "02_02_atlas_clustered.rds"))
atlas <- DietSeurat(atlas, layers = c("counts", "data"), dimreducs = NULL, graphs = NULL)

cells_out <- list(); sweep_out <- list()

for (cond in names(PAL_CONDITION)) {
  message("== ", cond)
  o <- subset(atlas, subset = condition == cond)
  VariableFeatures(o) <- select_hvg(o, pn)
  o <- ScaleData(o, verbose = FALSE)
  o <- RunPCA(o, npcs = pn$n_pcs, seed.use = params$seed, verbose = FALSE)
  o <- RunHarmony(o, group.by.vars = params$integration$key, dims.use = dims,
                  reduction.save = "harmony", verbose = FALSE)
  o <- RunUMAP(o, reduction = "harmony", dims = dims, n.neighbors = params$umap$n_neighbors,
               min.dist = params$umap$min_dist, seed.use = params$seed, verbose = FALSE)
  o <- FindNeighbors(o, reduction = "harmony", dims = dims, k.param = ps$k_neighbors,
                     verbose = FALSE)
  emb <- Embeddings(o, "harmony")[, dims]

  for (r in ps$resolution_sweep) {
    o <- FindClusters(o, resolution = r, random.seed = params$seed, verbose = FALSE)
    lab <- as.character(o$seurat_clusters)
    o[[paste0("state_res_", r)]] <- lab
    stab <- cluster_stability(emb, lab, resolution = r, n_boot = ps$stability_boot,
                              frac = ps$stability_frac, seed = params$seed,
                              k = ps$k_neighbors)
    sizes <- table(lab)[names(stab)]
    sweep_out[[paste(cond, r)]] <- data.frame(condition = cond, resolution = r,
                                              state = names(stab), n_cells = as.vector(sizes),
                                              stability = stab)
    message(sprintf("   res %.1f: %2d clusters, size-weighted stability %.2f", r, length(stab),
                    sum(stab * sizes) / sum(sizes)))
  }

  u <- Embeddings(o, "umap")
  res_cols <- paste0("state_res_", ps$resolution_sweep)
  cells_out[[cond]] <- data.frame(barcode = colnames(o), condition = cond,
                                  o[[]][, res_cols], umap_cond_1 = u[, 1], umap_cond_2 = u[, 2])
  saveRDS(o, file.path(obj_dir, sprintf("02_05_%s_states.rds", cond)))
  rm(o); invisible(gc())
}

data.table::fwrite(do.call(rbind, cells_out), file.path(res_dir, "02_05_cell_clusters_sweep.csv.gz"))
utils::write.csv(do.call(rbind, sweep_out), file.path(res_dir, "02_05_stability_sweep.csv"),
                 row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
