# =============================================================================
# 02_01_normalize_reduce.R
# -----------------------------------------------------------------------------
# Purpose : Normalise the filtered atlas, score the cell cycle, and compute two
#           embeddings: uncorrected PCA and Harmony on donor (never on
#           condition). Quantify how well donors and conditions mix in each,
#           so the choice of embedding is made from data.
# Inputs  : <objects>/01_qc/01_06_atlas_clean.rds
# Outputs : <objects>/02_atlas/02_01_atlas_reduced.rds
#           <results>/02_atlas/02_01_embeddings.csv.gz      (UMAPs + metadata)
#           <results>/02_atlas/02_01_mixing_per_cell.csv.gz (kNN mixing scores)
#           <results>/02_atlas/02_01_mixing_summary.csv
#           <results>/02_atlas/02_01_hvg.csv
# Feeds   : Fig 1 (atlas UMAP), Fig S2 (integration diagnostics)
# Params  : params$normalisation, params$umap, params$integration
# Runtime : ~10 min, ~8 GB RAM
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(BiocNeighbors)
})

STAGE  <- "02_atlas"
SCRIPT <- "02_01_normalize_reduce"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
pn <- params$normalisation; pu <- params$umap; pi <- params$integration

atlas <- readRDS(file.path(paths$objects, "01_qc", "01_06_atlas_clean.rds"))

# --- 1. Normalise, cell cycle, HVGs, PCA -------------------------------------

atlas <- NormalizeData(atlas, normalization.method = pn$method,
                       scale.factor = pn$scale_factor, verbose = FALSE)
atlas <- CellCycleScoring(atlas, s.features = cc.genes.updated.2019$s.genes,
                          g2m.features = cc.genes.updated.2019$g2m.genes)

# HVGs without genotype-driven genes (sex chromosomes, HLA; see R/analysis.R)
hvg <- select_hvg(atlas, pn)
VariableFeatures(atlas) <- hvg
atlas <- ScaleData(atlas, features = hvg, verbose = FALSE)
atlas <- RunPCA(atlas, npcs = pn$n_pcs_compute, seed.use = params$seed, verbose = FALSE)

dims <- seq_len(pn$n_pcs)

# --- 2. Harmony on donor -----------------------------------------------------

atlas <- RunHarmony(atlas, group.by.vars = pi$key, reduction.use = "pca",
                    dims.use = dims, reduction.save = "harmony", verbose = FALSE)

# --- 3. UMAPs ----------------------------------------------------------------

for (red in c("pca", "harmony")) {
  atlas <- RunUMAP(atlas, reduction = red, dims = dims,
                   n.neighbors = pu$n_neighbors, min.dist = pu$min_dist,
                   reduction.name = paste0("umap_", red), seed.use = params$seed,
                   verbose = FALSE)
}

# --- 4. Mixing diagnostics ---------------------------------------------------
# For each cell, among its k nearest neighbours: the fraction from the same
# donor, relative to that donor's share of cells in the same condition.
# 1 = donors perfectly mixed within the condition; > 1 = donor-specific
# neighbourhoods. The same for condition (expected >> 1: biology).

mixing <- function(emb, label, within = NULL) {
  knn <- findKNN(emb, k = pi$mixing_k, BNPARAM = KmknnParam())$index
  same <- rowMeans(matrix(label[knn], nrow = nrow(knn)) == label)
  grp <- if (is.null(within)) rep("all", length(label)) else within
  share <- ave(rep(1, length(label)), grp, label, FUN = length) /
           ave(rep(1, length(label)), grp, FUN = length)
  same / share
}

md <- atlas[[]]
mix <- data.frame(barcode = colnames(atlas), condition = md$condition, donor = md$donor)
for (red in c("pca", "harmony")) {
  emb <- Embeddings(atlas, red)[, dims]
  mix[[paste0("donor_enrich_", red)]]     <- mixing(emb, md$donor, within = md$condition)
  mix[[paste0("condition_enrich_", red)]] <- mixing(emb, md$condition)
}

mix_summary <- do.call(rbind, lapply(split(mix, mix$condition), function(d) data.frame(
  condition = d$condition[1],
  donor_enrich_pca         = stats::median(d$donor_enrich_pca),
  donor_enrich_harmony     = stats::median(d$donor_enrich_harmony),
  condition_enrich_pca     = stats::median(d$condition_enrich_pca),
  condition_enrich_harmony = stats::median(d$condition_enrich_harmony))))
print(mix_summary, digits = 3)

# --- 5. Write ----------------------------------------------------------------

emb_tab <- data.frame(
  barcode = colnames(atlas),
  md[, c("sample_id", "donor", "condition", "library", "nCount_RNA", "nFeature_RNA",
         "percent_mt", "S.Score", "G2M.Score", "Phase")],
  setNames(as.data.frame(Embeddings(atlas, "umap_pca")), c("umap_pca_1", "umap_pca_2")),
  setNames(as.data.frame(Embeddings(atlas, "umap_harmony")), c("umap_harmony_1", "umap_harmony_2")))

saveRDS(atlas, file.path(obj_dir, "02_01_atlas_reduced.rds"))
data.table::fwrite(emb_tab, file.path(res_dir, "02_01_embeddings.csv.gz"))
data.table::fwrite(mix, file.path(res_dir, "02_01_mixing_per_cell.csv.gz"))
utils::write.csv(mix_summary, file.path(res_dir, "02_01_mixing_summary.csv"), row.names = FALSE)
utils::write.csv(data.frame(gene = VariableFeatures(atlas)), file.path(res_dir, "02_01_hvg.csv"),
                 row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
