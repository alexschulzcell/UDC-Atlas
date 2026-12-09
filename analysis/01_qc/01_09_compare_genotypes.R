# =============================================================================
# 01_09_compare_genotypes.R
# -----------------------------------------------------------------------------
# Purpose : Check sample identity genetically, from the SNP counts of
#           01_08. Three questions:
#           (1) Within each library: do the genotype clusters vireo finds
#               without labels coincide with the OCM sample labels? Each
#               cluster is named after the individual that holds most of its
#               cells; a cell agrees if its cluster is its own individual.
#           (2) Across libraries: is each sample's pseudobulk genotype (UMIs
#               summed over its cells) identical to the other samples of the
#               same individual and different from everyone else? Metric:
#               non-reference concordance = identical calls among sites called
#               in both samples where at least one is not 0/0.
#           (3) Sex from genotype: heterozygous calls on chrX outside the
#               pseudoautosomal regions, relative to the autosomes (male = one X).
#               Recorded only: female cultures express mostly one X, so this
#               does not separate the sexes (sex check: XIST/chrY, Fig S1B).
#           Plus: genotype calls by RNA content (UMI quartile within library).
# Inputs  : <objects>/01_qc/01_08_snp_counts/<sample>/, 01_08_vireo/<library>/donor_ids.tsv
#           <results>/01_qc/01_01_cell_qc.csv.gz, 01_05_cell_qc_status.csv.gz,
#           01_06_cell_fragment_flag.csv.gz
# Outputs : <results>/01_qc/01_09_genotype_cells.csv.gz       (per cell: cluster, agreement)
#           <results>/01_qc/01_09_genotype_assignment.csv     (sample x cluster counts)
#           <results>/01_qc/01_09_genotype_agreement.csv      (per sample summary)
#           <results>/01_qc/01_09_genotype_calls_by_depth.csv (library x UMI quartile x call)
#           <results>/01_qc/01_09_genotype_concordance.csv    (sample pairs)
#           <results>/01_qc/01_09_genotype_sex.csv            (per sample)
# Feeds   : Fig S1a
# Params  : params$qc$genotype
# Runtime : ~2 min, ~2 GB RAM
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(data.table))

STAGE  <- "01_qc"
SCRIPT <- "01_09_compare_genotypes"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
pg <- params$qc$genotype

ss <- as.data.table(read_sample_sheet())
ss[, library := factor(library, levels = unique(library))]

# --- 1. Genotype clusters vs OCM labels ----------------------------------------------

final <- fread(file.path(res_dir, "01_05_cell_qc_status.csv.gz"))[
  fread(file.path(res_dir, "01_06_cell_fragment_flag.csv.gz"))[, .(barcode, fragment)],
  on = "barcode", fragment := i.fragment]
final <- final[qc_status == "kept" & !(fragment %in% TRUE), barcode]

cells <- rbindlist(lapply(levels(ss$library), function(lib) {
  v <- fread(file.path(obj_dir, "01_08_vireo", lib, "donor_ids.tsv"))
  bc <- rbindlist(lapply(ss[library == lib, sample_id], function(s)
    data.table(cell = fread(file.path(obj_dir, "01_08_barcodes", paste0(s, ".tsv")), header = FALSE)[[1]],
               sample_id = s)))
  v <- merge(bc, v, by = "cell")
  v[, `:=`(library = lib, donor = ss$donor[match(sample_id, ss$sample_id)])]
  # name each genotype cluster after the individual holding most of its singlets
  lab <- v[!donor_id %in% c("doublet", "unassigned"), .N, by = .(donor_id, donor)][
    order(-N)][, .SD[1], by = donor_id]
  if (anyDuplicated(lab$donor)) warning(lib, ": two clusters map to the same individual")
  v[, cluster_individual := lab$donor[match(donor_id, lab$donor_id)]]
  v[, call := fifelse(donor_id %in% c("doublet", "unassigned"), donor_id,
                      fifelse(cluster_individual == donor, "agrees", "other individual"))]
  v
}))
cells[, barcode := paste0(sample_id, "_", cell)]
cells[, final_cell := barcode %in% final]
stopifnot(all(ss$sample_id %in% cells$sample_id))

fwrite(cells[, .(barcode, sample_id, library, donor, genotype_cluster = donor_id, cluster_individual,
                 call, prob_max, prob_doublet, n_vars, final_cell)],
       file.path(res_dir, "01_09_genotype_cells.csv.gz"))

cluster_lab <- function(d) fifelse(d$donor_id %in% c("doublet", "unassigned"), d$donor_id,
                                   d$cluster_individual)
assign <- rbind(
  cells[, .(cells = "all", n = .N), by = .(library, sample_id, donor, cluster = cluster_lab(cells))],
  cells[final_cell == TRUE, .(cells = "final", n = .N),
        by = .(library, sample_id, donor, cluster = cluster_lab(cells[final_cell == TRUE]))])
assign[, pct := 100 * n / sum(n), by = .(cells, sample_id)]
fwrite(assign, file.path(res_dir, "01_09_genotype_assignment.csv"))

summ <- function(d) d[, .(n_cells = .N, n_assigned = sum(!call %in% c("doublet", "unassigned")),
                          pct_agree_of_assigned = 100 * sum(call == "agrees") /
                            sum(!call %in% c("doublet", "unassigned")),
                          pct_other_individual = 100 * mean(call == "other individual"),
                          pct_doublet = 100 * mean(call == "doublet"),
                          pct_unassigned = 100 * mean(call == "unassigned"),
                          median_snps_per_cell = as.numeric(median(n_vars))),
                      by = .(library, sample_id, donor)]
agree <- rbind(cbind(cells = "all", summ(cells)), cbind(cells = "final", summ(cells[final_cell == TRUE])))
fwrite(agree, file.path(res_dir, "01_09_genotype_agreement.csv"))

# calls by RNA content: UMI quartiles within each library (cells after QC). With OCM,
# cells of different samples cannot share a droplet, so mixed-genotype
# ("doublet") and off-label calls point to RNA-poor cells dominated by the
# library's shared ambient RNA rather than to swapped labels.
umi <- fread(file.path(res_dir, "01_01_cell_qc.csv.gz"), select = c("barcode", "nCount_RNA"))
fc <- merge(cells[final_cell == TRUE], umi, by = "barcode")
fc[, umi_quartile := paste0("Q", findInterval(frank(nCount_RNA) / .N, c(0.25, 0.5, 0.75), left.open = TRUE) + 1),
   by = library]
by_depth <- fc[, .(n = .N, median_umi = as.numeric(median(nCount_RNA)), median_snps = as.numeric(median(n_vars))),
               by = .(library, umi_quartile, call)]
by_depth[, pct := 100 * n / sum(n), by = .(library, umi_quartile)]
by_depth <- merge(by_depth, fc[, .(quartile_median_umi = as.numeric(median(nCount_RNA))),
                               by = .(library, umi_quartile)], by = c("library", "umi_quartile"))
setorder(by_depth, library, umi_quartile, call)
fwrite(by_depth, file.path(res_dir, "01_09_genotype_calls_by_depth.csv"))

# --- 2. Pseudobulk genotype per sample, pairwise concordance -----------------------

pseudobulk <- function(s) {
  d <- file.path(obj_dir, "01_08_snp_counts", s)
  sites <- fread(file.path(d, "cellSNP.base.vcf.gz"), skip = "#CHROM", sep = "\t",
                 select = 1:5, colClasses = list(character = 1))
  setnames(sites, 1, "CHROM")
  mm <- function(tag) fread(Sys.glob(file.path(d, sprintf("cellSNP.tag.%s.mtx*", tag)))[1],
                            skip = 3, col.names = c("site", "cell", "n"))[, .(n = sum(n)), by = site]
  dp <- mm("DP"); ad <- mm("AD")
  dp[ad, on = "site", ad := i.n][is.na(ad), ad := 0]
  dp <- dp[n >= pg$min_depth]
  dp[, af := ad / n]
  dp[, gt := fifelse(af <= pg$hom_max_af, 0L, fifelse(af >= 1 - pg$hom_max_af, 2L,
             fifelse(af >= pg$het_min_af & af <= 1 - pg$het_min_af, 1L, NA_integer_)))]
  dp <- dp[!is.na(gt)]
  data.table(sample_id = s, CHROM = sites$CHROM[dp$site], POS = sites$POS[dp$site],
             site_key = sites[dp$site, paste(CHROM, POS, REF, ALT, sep = ":")], depth = dp$n,
             af = dp$af, gt = dp$gt)
}
gt <- rbindlist(lapply(ss$sample_id, pseudobulk))

wide <- dcast(gt, site_key ~ sample_id, value.var = "gt")
ids <- ss$sample_id
pairs <- CJ(sample_a = ids, sample_b = ids)[match(sample_a, ids) < match(sample_b, ids)]
pairs[, c("n_shared", "n_informative", "nonref_concordance", "concordance") := {
  a <- wide[[sample_a]]; b <- wide[[sample_b]]
  both <- !is.na(a) & !is.na(b); inf <- both & (a > 0 | b > 0)
  list(sum(both), sum(inf), if (sum(inf) >= pg$min_shared_sites) mean(a[inf] == b[inf]) else NA_real_,
       if (sum(both) >= pg$min_shared_sites) mean(a[both] == b[both]) else NA_real_)
}, by = .(sample_a, sample_b)]
pairs[, `:=`(donor_a = ss$donor[match(sample_a, ss$sample_id)],
             donor_b = ss$donor[match(sample_b, ss$sample_id)])]
pairs[, same_individual := donor_a == donor_b]
fwrite(pairs, file.path(res_dir, "01_09_genotype_concordance.csv"))

# --- 3. Sex from genotype: heterozygosity on chrX outside the PARs ----------------

par <- do.call(rbind, pg$par_x)
in_par <- function(pos) Reduce(`|`, lapply(seq_len(nrow(par)), function(i) pos >= par[i, 1] & pos <= par[i, 2]))
gt[, region := fifelse(CHROM == "chrX", fifelse(in_par(POS), "par", "x"), "autosome")]
sex <- gt[region != "par", .(n_called = .N, pct_het = 100 * mean(gt == 1)), by = .(sample_id, region)]
sex <- dcast(sex, sample_id ~ region, value.var = c("n_called", "pct_het"))
sex[, x_to_autosome_het := pct_het_x / pct_het_autosome]
sex <- merge(ss[, .(sample_id, donor, library, sex)], sex, by = "sample_id", sort = FALSE)
fwrite(sex, file.path(res_dir, "01_09_genotype_sex.csv"))

print(agree[cells == "final"])
print(pairs[, .(min = min(nonref_concordance, na.rm = TRUE), max = max(nonref_concordance, na.rm = TRUE)),
            by = same_individual])
print(sex)

sessionInfo_to_log(STAGE, SCRIPT)
