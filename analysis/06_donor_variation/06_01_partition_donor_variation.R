# =============================================================================
# 06_01_partition_donor_variation.R
# -----------------------------------------------------------------------------
# Purpose : Describe how much of the expression variation is associated with
#           the donor, compared with the condition, and whether each donor's
#           deviation is preserved across conditions. Strictly descriptive
#: associations, n = 4 donors, no statement about causes.
#             (1) Variance partition per gene on the 4 x 3 pseudobulk logCPM
#                 (balanced two-way layout): fractions for donor, condition and
#                 residual (= donor x condition).
#             (2) Donor deviation = donor logCPM - mean over donors within a
#                 condition. Correlation of the 12 deviation vectors; same donor
#                 across conditions vs. different donors across conditions
#                 (deviations sum to zero within a condition, so different-donor
#                 correlations are biased below 0). Gene sets: HVGs, induction-
#                 responsive genes, HVGs without on/off (genotype-like) genes.
#             (3) Persistent donor genes: donor-dominated and with the same top
#                 donor in every condition.
#             (4) Donor x fate composition per condition, donor entropy per fate.
#             (5) Module scores per donor x condition, centred per condition
#                 (in units of the condition's cell-level SD).
# Inputs  : <results>/05_dynamics/05_02_pseudobulk_logcpm.csv.gz, 05_02_response_classes.csv.gz
#           <results>/02_atlas/02_01_hvg.csv, 02_01_embeddings.csv.gz
#           <results>/02_atlas/02_07_cell_fates.csv.gz, 02_04_module_scores_cells.csv.gz
# Outputs : <results>/06_donor_variation/06_01_variance_partition.csv.gz
#           <results>/06_donor_variation/06_01_variance_summary.csv
#           <results>/06_donor_variation/06_01_deviation_correlation.csv
#           <results>/06_donor_variation/06_01_deviation_persistence.csv
#           <results>/06_donor_variation/06_01_persistent_donor_genes.csv
#           <results>/06_donor_variation/06_01_persistent_gene_deviation.csv
#           <results>/06_donor_variation/06_01_fate_composition.csv
#           <results>/06_donor_variation/06_01_module_deviation.csv
# Feeds   : Fig 2, Fig 3a, b; Fig S2a; Additional file 3, sheet A
# Params  : params$donor_variation
# Runtime : ~1 min
# =============================================================================

source(here::here("R", "setup.R"))

STAGE  <- "06_donor_variation"
SCRIPT <- "06_01_partition_donor_variation"
res_dir <- out_dir("results", STAGE)
pv <- params$donor_variation
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
fate_class <- vapply(cfg$fates, `[[`, "", "class")
CONDS <- c("undiff", "chondro", "osteo")

lc <- data.table::fread(file.path(paths$results, "05_dynamics", "05_02_pseudobulk_logcpm.csv.gz"),
                        data.table = FALSE)
L <- as.matrix(lc[, -1]); rownames(L) <- lc$gene
units <- do.call(rbind, strsplit(colnames(L), "|", fixed = TRUE))
info <- data.frame(unit = colnames(L), donor = units[, 1], condition = units[, 2])
donors <- sort(unique(info$donor))
hvg <- utils::read.csv(file.path(paths$results, "02_atlas", "02_01_hvg.csv"))[[1]]
resp <- data.table::fread(file.path(paths$results, "05_dynamics", "05_02_response_classes.csv.gz"),
                          data.table = FALSE)
responsive <- resp$gene[resp$class != "not responsive"]

# --- 1. variance partition (balanced 4 x 3, one unit per cell) -------------------------

grand <- rowMeans(L)
m_d <- sapply(donors, function(d) rowMeans(L[, info$donor == d, drop = FALSE]))
m_c <- sapply(CONDS, function(c) rowMeans(L[, info$condition == c, drop = FALSE]))
ss_tot <- rowSums((L - grand)^2)
ss_d <- length(CONDS) * rowSums((m_d - grand)^2)
ss_c <- length(donors) * rowSums((m_c - grand)^2)
vp <- data.frame(gene = rownames(L), mean_logcpm = grand,
                 frac_donor = ss_d / ss_tot, frac_condition = ss_c / ss_tot,
                 frac_residual = pmax(1 - (ss_d + ss_c) / ss_tot, 0),
                 hvg = rownames(L) %in% hvg, responsive = rownames(L) %in% responsive)

# on/off genes: one donor (almost) silent, another clearly expressed, in every condition
cpm <- 2^L
onoff <- Reduce(`&`, lapply(CONDS, function(c) {
  x <- cpm[, info$condition == c, drop = FALSE]
  apply(x, 1, min) < pv$onoff_max_low_cpm & apply(x, 1, max) > pv$onoff_min_high_cpm
}))
vp$onoff <- onoff

# genotype genes excluded from every donor analysis, as from the HVGs
vp$genotype_gene <- vp$gene %in% genotype_genes(vp$gene)
message(sprintf("  %d genotype genes excluded", sum(vp$genotype_gene)))
vp <- vp[!vp$genotype_gene, ]; L <- L[vp$gene, ]

df_d <- length(donors) - 1; df_c <- length(CONDS) - 1; df_t <- ncol(L) - 1
sets <- list(all_tested = rep(TRUE, nrow(vp)), hvg = vp$hvg, responsive = vp$responsive,
             hvg_without_onoff = vp$hvg & !vp$onoff)
vsum <- do.call(rbind, lapply(names(sets), function(s) {
  x <- vp[sets[[s]], ]
  data.frame(gene_set = s, n_genes = nrow(x),
             median_frac_donor = stats::median(x$frac_donor),
             median_frac_condition = stats::median(x$frac_condition),
             median_frac_residual = stats::median(x$frac_residual),
             frac_genes_donor_gt_condition = mean(x$frac_donor > x$frac_condition),
             n_donor_dominated = sum(x$frac_donor >= pv$donor_dominant_frac),
             n_onoff = sum(x$onoff),
             # expected fractions for pure noise: degrees of freedom / (n - 1)
             null_frac_donor = df_d / df_t, null_frac_condition = df_c / df_t)
}))
print(vsum, digits = 3, row.names = FALSE)

# --- 2. donor deviations and their persistence across conditions ---------------------------

dev <- L
for (c in CONDS) {
  ix <- info$condition == c
  dev[, ix] <- L[, ix] - rowMeans(L[, ix, drop = FALSE])
}
cor_rows <- list(); pers_rows <- list()
for (s in names(sets)[-1]) {
  R <- stats::cor(dev[sets[[s]], ], method = "pearson")
  long <- as.data.frame(as.table(R), stringsAsFactors = FALSE)
  names(long) <- c("unit_a", "unit_b", "r")
  long$gene_set <- s
  cor_rows[[s]] <- long
  a <- info[match(long$unit_a, info$unit), ]; b <- info[match(long$unit_b, info$unit), ]
  cross <- a$condition != b$condition
  same <- a$donor == b$donor
  pers_rows[[s]] <- rbind(
    data.frame(gene_set = s, comparison = "same donor, other condition",
               donor = a$donor[cross & same], r = long$r[cross & same]),
    data.frame(gene_set = s, comparison = "other donor, other condition",
               donor = a$donor[cross & !same], r = long$r[cross & !same]))
}
cors <- do.call(rbind, cor_rows)
pers <- do.call(rbind, pers_rows)
pers_sum <- aggregate(r ~ gene_set + comparison, pers, function(x)
  c(median = stats::median(x), min = min(x), max = max(x), n = length(x)))
print(do.call(data.frame, pers_sum), digits = 3, row.names = FALSE)

# --- 3. persistent donor genes -----------------------------------------------------------------

top_donor <- sapply(CONDS, function(c) {
  x <- dev[, info$condition == c, drop = FALSE]
  info$donor[info$condition == c][apply(x, 1, which.max)]
})
rownames(top_donor) <- rownames(dev)
same_top <- apply(top_donor, 1, function(z) length(unique(z)) == 1)
pg <- vp[vp$frac_donor >= pv$donor_dominant_frac & same_top &
           vp$mean_logcpm >= pv$persistent_min_mean_logcpm, ]
pg$top_donor <- top_donor[pg$gene, 1]
pg <- pg[order(-pg$frac_donor), ]
message(sprintf("  %d persistent donor genes (%d on/off); per top donor: %s", nrow(pg),
                sum(pg$onoff), paste(names(table(pg$top_donor)), table(pg$top_donor),
                                     sep = " ", collapse = ", ")))
n_per <- pv$top_persistent_genes / length(donors)
top_pg <- do.call(rbind, lapply(split(pg, pg$top_donor), utils::head, n_per))
pg_dev <- data.frame(gene = rep(top_pg$gene, ncol(dev)), top_donor = rep(top_pg$top_donor, ncol(dev)),
                     frac_donor = rep(top_pg$frac_donor, ncol(dev)),
                     unit = rep(colnames(dev), each = nrow(top_pg)),
                     deviation_logcpm = as.vector(dev[top_pg$gene, ]))
pg_dev <- cbind(pg_dev, info[match(pg_dev$unit, info$unit), c("donor", "condition")])

# --- 4. donor x fate composition --------------------------------------------------------------

fates <- data.table::fread(file.path(paths$results, "02_atlas", "02_07_cell_fates.csv.gz"),
                           data.table = FALSE)
emb <- data.table::fread(file.path(paths$results, "02_atlas", "02_01_embeddings.csv.gz"),
                         data.table = FALSE, select = c("barcode", "nFeature_RNA"))
fates$nFeature_RNA <- emb$nFeature_RNA[match(fates$barcode, emb$barcode)]
fates$rel_genes <- fates$nFeature_RNA / ave(fates$nFeature_RNA, fates$condition, FUN = stats::median)
fates$depth_ok <- fates$rel_genes >= params$lineage_fidelity$depth_control_min_rel_genes
fz <- fates[fate_class[fates$fate] != "low_complexity", ]

comp <- do.call(rbind, lapply(CONDS, function(c) {
  x <- fz[fz$condition == c, ]
  tot <- table(factor(x$donor, levels = donors))
  do.call(rbind, lapply(sort(unique(x$fate)), function(f) {
    y <- x[x$fate == f, ]
    n <- table(factor(y$donor, levels = donors))
    w <- n / tot
    data.frame(condition = c, fate = f, donor = donors, n_cells = as.integer(n),
               frac_of_donor = as.numeric(n / tot),
               donor_share_weighted = as.numeric(w / sum(w)),
               donor_entropy = donor_entropy(y$donor, tot))
  }))
}))
comp$fate_class <- fate_class[comp$fate]

# --- 5. module scores per donor x condition ---------------------------------------------------

ms <- data.table::fread(file.path(paths$results, "02_atlas", "02_04_module_scores_cells.csv.gz"),
                        data.table = FALSE)
ms <- merge(fz[fz$depth_ok, c("barcode", "donor", "condition")], ms, by = "barcode")
mods <- setdiff(names(ms), c("barcode", "donor", "condition"))
mdev <- do.call(rbind, lapply(CONDS, function(c) {
  x <- ms[ms$condition == c, ]
  mu <- sapply(mods, function(m) tapply(x[[m]], x$donor, mean))[donors, , drop = FALSE]
  sdv <- sapply(mods, function(m) stats::sd(x[[m]]))
  z <- sweep(sweep(mu, 2, colMeans(mu)), 2, sdv, "/")
  data.frame(condition = c, donor = rep(donors, length(mods)), module = rep(mods, each = length(donors)),
             mean_score = as.vector(mu), deviation_sd = as.vector(z))
}))
key <- paste(mdev$module, mdev$donor)
mdev$same_sign_all_conditions <- ave(sign(mdev$deviation_sd), key,
                                     FUN = function(z) abs(sum(z)) == length(CONDS)) == 1

data.table::fwrite(vp, file.path(res_dir, "06_01_variance_partition.csv.gz"))
utils::write.csv(vsum, file.path(res_dir, "06_01_variance_summary.csv"), row.names = FALSE)
utils::write.csv(cors, file.path(res_dir, "06_01_deviation_correlation.csv"), row.names = FALSE)
utils::write.csv(pers, file.path(res_dir, "06_01_deviation_persistence.csv"), row.names = FALSE)
utils::write.csv(pg, file.path(res_dir, "06_01_persistent_donor_genes.csv"), row.names = FALSE)
utils::write.csv(pg_dev, file.path(res_dir, "06_01_persistent_gene_deviation.csv"), row.names = FALSE)
utils::write.csv(comp, file.path(res_dir, "06_01_fate_composition.csv"), row.names = FALSE)
utils::write.csv(mdev, file.path(res_dir, "06_01_module_deviation.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
