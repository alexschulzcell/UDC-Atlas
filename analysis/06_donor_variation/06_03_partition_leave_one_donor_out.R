# =============================================================================
# 06_03_partition_leave_one_donor_out.R
# -----------------------------------------------------------------------------
# Purpose : Repeat the variance partition, the donor-led share and the
#           persistence of donor deviations on every 3-donor x 3-medium subset,
#           so that no single donor carries the result. With three donors both
#           factors have 2 df. Gene sets: all expressed genes, the most variable
#           genes of the full atlas, the most variable genes reselected within
#           each subset, and the medium-responsive genes.
# Inputs  : <results>/06_donor_variation/06_01_variance_partition.csv.gz
#           <results>/05_dynamics/05_02_pseudobulk_logcpm.csv.gz
# Outputs : <results>/06_donor_variation/06_03_leave_one_donor_out_partition.csv
#           <results>/06_donor_variation/06_03_leave_one_donor_out_persistence.csv
# Feeds   : Fig 1d (ticks), Fig 3a; Additional file 2, Fig. S2b, c; Additional file 3, sheet D
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))
STAGE   <- "06_donor_variation"
res_dir <- out_dir("results", STAGE)
CONDS <- c("undiff", "chondro", "osteo")

vp <- data.table::fread(file.path(paths$results, "06_donor_variation", "06_01_variance_partition.csv.gz"),
                        data.table = FALSE)
lc <- data.table::fread(file.path(paths$results, "05_dynamics", "05_02_pseudobulk_logcpm.csv.gz"),
                        data.table = FALSE)
L_all <- as.matrix(lc[, -1]); rownames(L_all) <- lc$gene
L_all <- L_all[vp$gene, ]
info_all <- data.frame(unit = colnames(L_all),
                       donor = sub("\\|.*", "", colnames(L_all)),
                       condition = sub(".*\\|", "", colnames(L_all)))
donors_all <- sort(unique(info_all$donor))
n_hvg <- sum(vp$hvg)

partition <- function(L, info) {
  donors <- sort(unique(info$donor))
  grand <- rowMeans(L)
  m_d <- sapply(donors, function(d) rowMeans(L[, info$donor == d, drop = FALSE]))
  m_c <- sapply(CONDS, function(c) rowMeans(L[, info$condition == c, drop = FALSE]))
  ss_tot <- rowSums((L - grand)^2)
  df_d <- length(donors) - 1; df_c <- length(CONDS) - 1; df_t <- ncol(L) - 1
  fd <- length(CONDS) * rowSums((m_d - grand)^2) / ss_tot
  fc <- length(donors) * rowSums((m_c - grand)^2) / ss_tot
  data.frame(gene = rownames(L), frac_donor = fd, frac_condition = fc,
             donor_led = fd / (df_d / df_t) > fc / (df_c / df_t),
             pb_var = apply(L, 1, stats::var))
}

persistence <- function(L, info, keep) {
  dev <- L
  for (c in CONDS) { ix <- info$condition == c; dev[, ix] <- L[, ix] - rowMeans(L[, ix, drop = FALSE]) }
  R <- stats::cor(dev[keep, ])
  pr <- which(upper.tri(R), arr.ind = TRUE)
  a <- info[pr[, 1], ]; b <- info[pr[, 2], ]
  cross <- a$condition != b$condition
  data.frame(same_donor = stats::median(R[pr][cross & a$donor == b$donor]),
             other_donor = stats::median(R[pr][cross & a$donor != b$donor]),
             null_other = -1 / (length(unique(info$donor)) - 1))  # centring alone gives this
}

subsets <- c(list(none = donors_all), setNames(lapply(donors_all, function(d) setdiff(donors_all, d)),
                                                 donors_all))
part_rows <- list(); pers_rows <- list()
for (drop in names(subsets)) {
  keep_units <- info_all$donor %in% subsets[[drop]]
  L <- L_all[, keep_units]; info <- info_all[keep_units, ]
  L <- L[apply(L, 1, stats::var) > 0, ]
  p <- partition(L, info)
  hvg_new <- p$gene[order(-p$pb_var)][seq_len(n_hvg)]
  sets <- list(all_tested = rep(TRUE, nrow(p)),
               hvg_original = p$gene %in% vp$gene[vp$hvg],
               hvg_reselected = p$gene %in% hvg_new,
               responsive = p$gene %in% vp$gene[vp$responsive])
  for (s in names(sets)) {
    x <- p[sets[[s]], ]
    part_rows[[paste(drop, s)]] <- data.frame(
      left_out = drop, gene_set = s, n_genes = nrow(x),
      median_frac_donor = stats::median(x$frac_donor),
      median_frac_condition = stats::median(x$frac_condition),
      donor_led = mean(x$donor_led))
    pers_rows[[paste(drop, s)]] <- cbind(left_out = drop, gene_set = s,
                                         persistence(L, info, rownames(L) %in% x$gene))
  }
}
part <- do.call(rbind, part_rows); pers <- do.call(rbind, pers_rows)
utils::write.csv(part, file.path(res_dir, "06_03_leave_one_donor_out_partition.csv"), row.names = FALSE)
utils::write.csv(pers, file.path(res_dir, "06_03_leave_one_donor_out_persistence.csv"), row.names = FALSE)
print(part, digits = 3, row.names = FALSE)
print(pers, digits = 3, row.names = FALSE)

sessionInfo_to_log()
