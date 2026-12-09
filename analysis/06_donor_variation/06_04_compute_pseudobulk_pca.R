# =============================================================================
# 06_04_compute_pseudobulk_pca.R
# -----------------------------------------------------------------------------
# Purpose : Principal component analysis of the 12 donor x medium pseudobulk
#           profiles (log CPM of the most variable genes, centred, not scaled),
#           without any batch correction. Descriptive only.
# Inputs  : <results>/06_donor_variation/06_01_variance_partition.csv.gz
#           <results>/05_dynamics/05_02_pseudobulk_logcpm.csv.gz
# Outputs : <results>/06_donor_variation/06_04_pseudobulk_pca.csv
#           <results>/06_donor_variation/06_04_pseudobulk_pca_variance.csv
# Feeds   : Fig 1b, c
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))
STAGE   <- "06_donor_variation"
res_dir <- out_dir("results", STAGE)

vp <- data.table::fread(file.path(paths$results, "06_donor_variation", "06_01_variance_partition.csv.gz"),
                        data.table = FALSE)
lc <- data.table::fread(file.path(paths$results, "05_dynamics", "05_02_pseudobulk_logcpm.csv.gz"),
                        data.table = FALSE)
L <- as.matrix(lc[, -1]); rownames(L) <- lc$gene
L <- L[vp$gene[vp$hvg], ]
pc <- stats::prcomp(t(L), center = TRUE, scale. = FALSE)
ve <- pc$sdev^2 / sum(pc$sdev^2)
x <- data.frame(unit = colnames(L), donor = sub("\\|.*", "", colnames(L)), medium = sub(".*\\|", "", colnames(L)),
                PC1 = pc$x[, 1], PC2 = pc$x[, 2], PC3 = pc$x[, 3])
utils::write.csv(x, file.path(res_dir, "06_04_pseudobulk_pca.csv"), row.names = FALSE)
utils::write.csv(data.frame(pc = paste0("PC", seq_along(ve)), frac = ve),
                 file.path(res_dir, "06_04_pseudobulk_pca_variance.csv"), row.names = FALSE)
print(x, digits = 3); print(round(100 * ve[1:5], 1))

sessionInfo_to_log()
