# =============================================================================
# 06_02_tabulate_gene_dominance.R
# -----------------------------------------------------------------------------
# Purpose : For every gene of the variance partition (06_01), name the factor
#           that explains more variance, donor or medium, and the level that
#           departs most from the grand mean. Donor (3 df) and medium (2 df) are
#           compared per degree of freedom, so that noise favours neither.
#           Descriptive only.
# Inputs  : <results>/06_donor_variation/06_01_variance_partition.csv.gz
#           <results>/05_dynamics/05_02_pseudobulk_logcpm.csv.gz
# Outputs : <results>/06_donor_variation/06_02_gene_dominance.csv
#           <results>/06_donor_variation/06_02_gene_dominance_summary.csv
# Feeds   : Fig 1d; Additional file 2, Fig. S2a
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))
STAGE   <- "06_donor_variation"
res_dir <- out_dir("results", STAGE)

vp <- data.table::fread(file.path(paths$results, "06_donor_variation", "06_01_variance_partition.csv.gz"),
                        data.table = FALSE)
pb <- data.table::fread(file.path(paths$results, "05_dynamics", "05_02_pseudobulk_logcpm.csv.gz"),
                        data.table = FALSE)
rownames(pb) <- pb$gene; pb$gene <- NULL
pb <- as.matrix(pb[intersect(vp$gene, rownames(pb)), ])
donor  <- sub("\\|.*", "", colnames(pb))
medium <- sub(".*\\|", "", colnames(pb))

dev_by <- function(f) {
  m <- sapply(split(seq_len(ncol(pb)), f), function(j) rowMeans(pb[, j, drop = FALSE]))
  abs(m - rowMeans(pb))
}
dd <- dev_by(donor); dm <- dev_by(medium)
res <- data.frame(gene = rownames(pb),
                  top_donor  = colnames(dd)[max.col(dd, ties.method = "first")],
                  top_medium = colnames(dm)[max.col(dm, ties.method = "first")])
res <- merge(vp[, c("gene", "frac_donor", "frac_condition", "hvg", "responsive")], res, by = "gene")
# fair comparison: variance per degree of freedom (donor 3 df, medium 2 df, of 11). Under pure noise
# both ratios are 1, so a gene is donor-led only if the donor explains more than its share of df.
DF_D <- length(unique(donor)) - 1; DF_M <- length(unique(medium)) - 1; DF_T <- ncol(pb) - 1
res$excess_donor  <- res$frac_donor / (DF_D / DF_T)
res$excess_medium <- res$frac_condition / (DF_M / DF_T)
res$dominant <- ifelse(res$excess_donor > res$excess_medium, "donor", "medium")
res$key <- ifelse(res$dominant == "donor", res$top_donor, res$top_medium)
utils::write.csv(res, file.path(res_dir, "06_02_gene_dominance.csv"), row.names = FALSE)
print(table(res$key[res$hvg]))

# share of genes per key and gene set (Fig. 1G)
sets <- list(hvg = res$hvg, all_tested = rep(TRUE, nrow(res)), responsive = res$responsive)
summ <- do.call(rbind, lapply(names(sets), function(s) {
  k <- res$key[sets[[s]]]
  tab <- table(factor(k, levels = c("D1", "D2", "D3", "D4", "undiff", "chondro", "osteo")))
  data.frame(gene_set = s, key = names(tab), n = as.vector(tab), frac = as.vector(tab) / length(k))
}))
utils::write.csv(summ, file.path(res_dir, "06_02_gene_dominance_summary.csv"), row.names = FALSE)

sessionInfo_to_log()
