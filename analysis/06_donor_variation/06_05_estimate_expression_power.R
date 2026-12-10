# =============================================================================
# 06_05_estimate_expression_power.R
# -----------------------------------------------------------------------------
# Purpose : Gene level: how many donors per group, given the donor variation
#           of this atlas? Biological coefficient of variation (BCV) between
#           donors from the pseudobulk (12 profiles, donor x medium), edgeR
#           with design ~ medium (donor differences stay in the dispersion)
#           and, for comparison, ~ donor + medium (residual only). Per gene,
#           the donors per group needed to detect a fold change FC with the
#           given power (two-sided z test on the log scale):
#           n = 2 (z_{1-a/2} + z_{power})^2 (1/mu + BCV^2) / ln(FC)^2,
#           mu = mean pseudobulk count (library size scaled to the median).
#           Reported as the share of genes reachable with n donors.
# Inputs  : <objects>/01_qc/01_06_atlas_clean.rds
# Outputs : <results>/06_donor_variation/06_05_bcv.csv.gz (gene, mean_count, bcv_medium, bcv_donor_medium)
#           <results>/06_donor_variation/06_05_bcv_summary.csv
#           <results>/06_donor_variation/06_05_power.csv (alpha, fc, n, share_genes, median_n)
# Feeds   : Additional file 2, Fig S5d; Additional file 3, sheet F
# Params  : params$col2a1_igf1$expression_power
# Runtime : ~3 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({ library(Seurat); library(edgeR) })
STAGE <- "06_donor_variation"
out <- out_dir("results", STAGE)
ep <- params$col2a1_igf1$expression_power

atlas <- readRDS(file.path(paths$objects, "01_qc", "01_06_atlas_clean.rds"))
cnt <- LayerData(atlas, layer = "counts")
unit <- paste(atlas$donor, atlas$condition, sep = "|")
pb <- sapply(split(seq_len(ncol(atlas)), unit), function(ix) Matrix::rowSums(cnt[, ix, drop = FALSE]))
rm(atlas, cnt); invisible(gc())
info <- data.frame(unit = colnames(pb), do.call(rbind, strsplit(colnames(pb), "|", fixed = TRUE)))
names(info)[2:3] <- c("donor", "condition")

y <- DGEList(pb, samples = info)
d_med <- model.matrix(~ condition, data = info)
d_full <- model.matrix(~ donor + condition, data = info)
keep <- filterByExpr(y, d_full)
y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
y1 <- estimateDisp(y, d_med); y2 <- estimateDisp(y, d_full)
mu <- rowMeans(cpm(y, normalized.lib.sizes = TRUE)) * stats::median(y$samples$lib.size * y$samples$norm.factors) / 1e6
bcv <- data.frame(gene = rownames(y), mean_count = mu, bcv_medium = sqrt(y1$tagwise.dispersion),
                  bcv_donor_medium = sqrt(y2$tagwise.dispersion))
data.table::fwrite(bcv, file.path(out, "06_05_bcv.csv.gz"))
summ <- data.frame(design = c("~ medium (donor in dispersion)", "~ donor + medium (residual)"),
                   common_bcv = sqrt(c(y1$common.dispersion, y2$common.dispersion)),
                   median_tagwise = c(stats::median(bcv$bcv_medium), stats::median(bcv$bcv_donor_medium)),
                   q75_tagwise = c(stats::quantile(bcv$bcv_medium, 0.75), stats::quantile(bcv$bcv_donor_medium, 0.75)),
                   n_genes = nrow(bcv))
utils::write.csv(summ, file.path(out, "06_05_bcv_summary.csv"), row.names = FALSE)
print(summ, digits = 3)

pw <- do.call(rbind, lapply(ep$alpha, function(a) do.call(rbind, lapply(ep$fold_change, function(fc) {
  need <- 2 * (stats::qnorm(1 - a / 2) + stats::qnorm(ep$power))^2 * (1 / bcv$mean_count + bcv$bcv_medium^2) / log(fc)^2
  data.frame(alpha = a, fc = fc, n = 2:30, share_genes = vapply(2:30, function(n) mean(need <= n), 0),
             median_n = stats::median(need))
}))))
utils::write.csv(pw, file.path(out, "06_05_power.csv"), row.names = FALSE)
print(pw[pw$n %in% c(2, 3, 4, 6, 8, 10, 15, 20), ], digits = 2, row.names = FALSE)

sessionInfo_to_log()
