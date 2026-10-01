# =============================================================================
# 05_01_assess_trajectory_applicability.R
# -----------------------------------------------------------------------------
# Purpose : Decide from data whether a trajectory between the undifferentiated
#           and the induced states can be fitted at all. For every cell, the
#           share of its k nearest neighbours that come from another condition
#           is computed within each donor (so donor differences cannot create
#           or hide bridges), in two spaces: the Harmony (donor) embedding and
#           the uncorrected PCA. A "bridge" cell has >= bridge_min_foreign
#           neighbours from the other condition. Verdict per donor and
#           condition pair from the share of bridge cells. Also: the position
#           of the cells on the embryonic-limb chondrocyte axis (probability
#           mass on axis vs. side-branch vs. osteogenic cell types).
# Inputs  : <objects>/02_atlas/02_02_atlas_clustered.rds
#           <results>/02_atlas/02_03_mapping_limb_zhang2023_cells.csv.gz
#           <results>/02_atlas/02_07_cell_fates.csv.gz, 02_01_embeddings.csv.gz
# Outputs : <results>/05_dynamics/05_01_bridges.csv          (donor x pair x space)
#           <results>/05_dynamics/05_01_cell_neighbours.csv.gz
#           <results>/05_dynamics/05_01_limb_axis_mass.csv   (donor x condition)
# Feeds   : Fig 5
# Params  : params$dynamics
# Runtime : ~5 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(BiocNeighbors)
})

STAGE  <- "05_dynamics"
SCRIPT <- "05_01_assess_trajectory_applicability"
res_dir <- out_dir("results", STAGE)
p <- params$dynamics
dims <- seq_len(params$normalisation$n_pcs)

atlas <- readRDS(file.path(paths$objects, "02_atlas", "02_02_atlas_clustered.rds"))
md <- atlas[[]]
spaces <- list(harmony = Embeddings(atlas, "harmony")[, dims],
               pca     = Embeddings(atlas, "pca")[, dims])
rm(atlas); invisible(gc())

conds <- names(PAL_CONDITION)
pairs <- utils::combn(conds, 2, simplify = FALSE)

nb_rows <- list(); br_rows <- list()
for (sp in names(spaces)) {
  for (dn in sort(unique(md$donor))) {
    ix <- which(md$donor == dn)
    knn <- findKNN(spaces[[sp]][ix, ], k = p$knn_k, BNPARAM = KmknnParam())$index
    cond_nb <- matrix(md$condition[ix][knn], nrow = length(ix))
    share <- sapply(conds, function(cc) rowMeans(cond_nb == cc))
    nb_rows[[paste(sp, dn)]] <- data.frame(barcode = rownames(md)[ix], space = sp, donor = dn,
                                           condition = md$condition[ix],
                                           setNames(as.data.frame(share), paste0("nb_", conds)))
    for (pr in pairs) {
      a <- md$condition[ix] == pr[1]; b <- md$condition[ix] == pr[2]
      bridge_a <- share[a, pr[2]] >= p$bridge_min_foreign
      bridge_b <- share[b, pr[1]] >= p$bridge_min_foreign
      frac <- (sum(bridge_a) + sum(bridge_b)) / (sum(a) + sum(b))
      br_rows[[paste(sp, dn, pr[1], pr[2])]] <- data.frame(
        space = sp, donor = dn, pair = paste(pr, collapse = "-"),
        n_cells = sum(a) + sum(b), frac_bridge = frac,
        median_foreign_share = stats::median(c(share[a, pr[2]], share[b, pr[1]])),
        verdict = if (frac >= p$verdict_shared) "shared neighbourhoods"
                  else if (frac >= p$verdict_weak) "weak" else "separate islands")
    }
  }
}
bridges <- do.call(rbind, br_rows)
print(bridges[bridges$space == "harmony", c("donor", "pair", "frac_bridge", "verdict")], digits = 2,
      row.names = FALSE)

# --- limb chondrocyte axis: where does the probability mass sit? ---------------------

m <- data.table::fread(file.path(paths$results, "02_atlas", "02_03_mapping_limb_zhang2023_cells.csv.gz"),
                       data.table = FALSE)
emb <- data.table::fread(file.path(paths$results, "02_atlas", "02_01_embeddings.csv.gz"), data.table = FALSE)
m <- merge(emb[, c("barcode", "donor", "condition", "nFeature_RNA")], m, by = "barcode")
m <- m[m$nFeature_RNA / ave(m$nFeature_RNA, m$condition, FUN = stats::median) >=
         params$lineage_fidelity$depth_control_min_rel_genes, ]
mass <- function(labs) rowSums(m[, paste0("pred_", labs), drop = FALSE])
m$axis <- mass(p$limb_axis); m$side <- mass(p$limb_side); m$osteo <- mass(p$limb_osteo)
m$other <- 1 - m$axis - m$side - m$osteo
axis_mass <- aggregate(cbind(axis, side, osteo, other) ~ donor + condition, m, mean)

data.table::fwrite(do.call(rbind, nb_rows), file.path(res_dir, "05_01_cell_neighbours.csv.gz"))
utils::write.csv(bridges, file.path(res_dir, "05_01_bridges.csv"), row.names = FALSE)
utils::write.csv(axis_mass, file.path(res_dir, "05_01_limb_axis_mass.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
