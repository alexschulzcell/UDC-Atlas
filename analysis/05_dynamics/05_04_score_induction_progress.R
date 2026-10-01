# =============================================================================
# 05_04_score_induction_progress.R
# -----------------------------------------------------------------------------
# Purpose : Order induced cells by how far they have moved from the
#           undifferentiated state of their own donor. Per donor d and
#           induced condition c, in the uncorrected PCA: u = centroid of d's
#           undifferentiated cells, v = centroid of d's c cells; progress of a
#           c cell x = ((x - u) . (v - u)) / |v - u|^2  (0 = undiff centroid,
#           1 = induced centroid). Undifferentiated cells are projected
#           onto the same axis as the reference distribution. Then:
#             (1) distribution of progress per donor and fate; share of
#                 induced cells that stay undiff-like and share of all cells
#                 in the intermediate band (a continuum would fill it);
#                 coupling of progress with relative gene count;
#             (2) genes that follow progress within the induced library only
#                 (Spearman per donor; consistent in >= gene_min_donors);
#             (3) concordance of these within-library trends with the paired
#                 pseudobulk response (05_02), which is confounded by library.
#                 Agreement means the bulk response is carried by cell-to-cell
#                 variation inside one library, not by a library effect.
#                 Partly circular: the axis is built from the same response,
#                 so the sign agreement is an upper bound.
#           Descriptive; progress is an ordering within a snapshot, not time.
# Inputs  : <objects>/02_atlas/02_02_atlas_clustered.rds   (PCA, data layer)
#           <results>/02_atlas/02_07_cell_fates.csv.gz, 02_01_embeddings.csv.gz
#           <results>/05_dynamics/05_02_de_<condition>_vs_undiff.csv.gz
# Outputs : <results>/05_dynamics/05_04_cell_progress.csv.gz
#           <results>/05_dynamics/05_04_progress_by_fate.csv
#           <results>/05_dynamics/05_04_progress_by_donor.csv
#           <results>/05_dynamics/05_04_gene_trends.csv.gz
#           <results>/05_dynamics/05_04_bulk_concordance.csv
# Feeds   : Fig 5
# Params  : params$dynamics$progress
# Runtime : ~1 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "05_dynamics"
SCRIPT <- "05_04_score_induction_progress"
res_dir <- out_dir("results", STAGE)
pp <- params$dynamics$progress
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
fate_class <- vapply(cfg$fates, `[[`, "", "class")

atlas <- readRDS(file.path(paths$objects, "02_atlas", "02_02_atlas_clustered.rds"))
P <- Embeddings(atlas, "pca")[, seq_len(pp$dims)]
E <- LayerData(atlas, layer = "data")
hvg <- VariableFeatures(atlas)
md <- atlas[[]]
rm(atlas); invisible(gc())

fates <- data.table::fread(file.path(paths$results, "02_atlas", "02_07_cell_fates.csv.gz"),
                           data.table = FALSE)
md$fate <- fates$fate[match(rownames(md), fates$barcode)]
md$rel_genes <- md$nFeature_RNA / ave(md$nFeature_RNA, md$condition, FUN = stats::median)
md$depth_ok <- md$rel_genes >= params$lineage_fidelity$depth_control_min_rel_genes

# --- 1. progress per cell -------------------------------------------------------------

prog_rows <- list()
for (cond in pp$conditions) for (dn in sort(unique(md$donor))) {
  iu <- which(md$donor == dn & md$condition == "undiff")
  ic <- which(md$donor == dn & md$condition == cond)
  u <- colMeans(P[iu, ]); v <- colMeans(P[ic, ]); d <- v - u
  ia <- c(iu, ic)
  prog <- as.vector(sweep(P[ia, , drop = FALSE], 2, u) %*% d) / sum(d^2)
  prog_rows[[paste(cond, dn)]] <- data.frame(barcode = rownames(md)[ia], axis = cond,
                                             condition = md$condition[ia], donor = dn,
                                             fate = md$fate[ia], depth_ok = md$depth_ok[ia],
                                             rel_genes = md$rel_genes[ia],
                                             progress = prog, axis_length = sqrt(sum(d^2)))
}
prog <- do.call(rbind, prog_rows)
prog$fate_class <- fate_class[prog$fate]

by_fate <- aggregate(progress ~ axis + condition + donor + fate, prog[prog$depth_ok, ],
                     function(x) c(median = stats::median(x), q25 = stats::quantile(x, 0.25, names = FALSE),
                                   q75 = stats::quantile(x, 0.75, names = FALSE), n = length(x)))
by_fate <- do.call(data.frame, by_fate)

ok <- prog[prog$depth_ok, ]
split_ok <- split(ok, list(ok$axis, ok$donor), drop = TRUE)
by_donor <- do.call(rbind, lapply(split_ok, function(x) {
  ind <- x$condition == x$axis[1]
  data.frame(axis = x$axis[1], donor = x$donor[1],
             n_undiff = sum(!ind), n_induced = sum(ind),
             frac_induced_undiff_like = mean(x$progress[ind] < pp$undiff_like_below),
             frac_undiff_induced_like = mean(x$progress[!ind] >= pp$undiff_like_below),
             frac_all_intermediate = mean(x$progress >= pp$intermediate_band[1] &
                                            x$progress <= pp$intermediate_band[2]),
             rho_progress_rel_genes_induced = suppressWarnings(
               stats::cor(x$progress[ind], x$rel_genes[ind], method = "spearman")))
}))
print(by_donor, digits = 3, row.names = FALSE)

# --- 2. gene trends along progress, within the induced library --------------------------

trend_rows <- list()
for (cond in pp$conditions) for (dn in sort(unique(prog$donor))) {
  x <- prog[prog$axis == cond & prog$condition == cond & prog$donor == dn & prog$depth_ok &
              prog$fate_class != "low_complexity", ]
  M <- as.matrix(E[hvg, x$barcode])
  rho <- apply(M, 1, function(g) suppressWarnings(stats::cor(g, x$progress, method = "spearman")))
  trend_rows[[paste(cond, dn)]] <- data.frame(condition = cond, donor = dn, gene = hvg, rho = rho,
                                              n_cells = nrow(x))
}
trends <- do.call(rbind, trend_rows)
key <- paste(trends$condition, trends$gene)
trends$n_up   <- ave(trends$rho >=  pp$gene_min_abs_rho, key, FUN = function(z) sum(z, na.rm = TRUE))
trends$n_down <- ave(trends$rho <= -pp$gene_min_abs_rho, key, FUN = function(z) sum(z, na.rm = TRUE))
trends$median_rho <- ave(trends$rho, key, FUN = function(z) stats::median(z, na.rm = TRUE))
trends$consistent <- ifelse(trends$n_up >= pp$gene_min_donors, "up",
                     ifelse(trends$n_down >= pp$gene_min_donors, "down", "none"))

# --- 3. concordance with the paired pseudobulk response ---------------------------------------

conc_rows <- list()
for (cond in pp$conditions) {
  de <- data.table::fread(file.path(res_dir, sprintf("05_02_de_%s_vs_undiff.csv.gz", cond)),
                          data.table = FALSE)
  tr <- unique(trends[trends$condition == cond, c("gene", "median_rho", "consistent")])
  j <- merge(tr, de[, c("gene", "logFC", "FDR", "significant")], by = "gene")
  sig <- j[j$significant, ]
  conc_rows[[cond]] <- data.frame(
    condition = cond, n_hvg_tested = nrow(j), n_bulk_significant = nrow(sig),
    frac_bulk_sig_same_sign_as_within_library = mean(sign(sig$median_rho) == sign(sig$logFC), na.rm = TRUE),
    frac_bulk_sig_with_consistent_within_trend = mean(
      (sig$consistent == "up" & sig$logFC > 0) | (sig$consistent == "down" & sig$logFC < 0)),
    spearman_logFC_vs_median_rho = stats::cor(j$logFC, j$median_rho, method = "spearman",
                                              use = "complete.obs"))
}
conc <- do.call(rbind, conc_rows)
print(conc, digits = 3, row.names = FALSE)

data.table::fwrite(prog, file.path(res_dir, "05_04_cell_progress.csv.gz"))
utils::write.csv(by_fate, file.path(res_dir, "05_04_progress_by_fate.csv"), row.names = FALSE)
utils::write.csv(by_donor, file.path(res_dir, "05_04_progress_by_donor.csv"), row.names = FALSE)
data.table::fwrite(trends, file.path(res_dir, "05_04_gene_trends.csv.gz"))
utils::write.csv(conc, file.path(res_dir, "05_04_bulk_concordance.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
