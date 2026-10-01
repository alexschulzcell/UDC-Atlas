# =============================================================================
# 01_01_load_ocm_samples.R
# -----------------------------------------------------------------------------
# Purpose : Load the Cell Ranger per-sample filtered matrices of all 16 samples
#           (atlas: 4 donors x 3 conditions; COL2A1: 2 patients x +/- IGF1),
#           attach the sample sheet, and compute per-cell QC metrics.
#           Nothing is filtered here.
# Inputs  : <data_raw>/metadata/samples.csv
#           <data_raw>/**/per_sample_outs/<id>/sample_filtered_feature_bc_matrix.h5
#           <data_raw>/**/per_sample_outs/<id>/metrics_summary.csv
# Outputs : <objects>/01_qc/01_01_atlas_unfiltered.rds      (Seurat, 12 samples)
#           <objects>/01_qc/01_01_col2a1_unfiltered.rds     (Seurat, 4 samples)
#           <results>/01_qc/01_01_cell_qc.csv.gz            (per-cell metrics)
#           <results>/01_qc/01_01_sample_summary.csv        (per-sample summary)
#           <results>/01_qc/01_01_identity_genes_pseudobulk.csv
#                     (XIST / chrY for sex; GSTM1 / GSTT2B, common deletion
#                      polymorphisms, as a genetic fingerprint of donor identity)
# Feeds   : Fig S1 (cells per sample, QC distributions, sex and donor identity)
# Runtime : ~3 min, ~6 GB RAM
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

STAGE  <- "01_qc"
SCRIPT <- "01_01_load_ocm_samples"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)

Y_GENES <- c("RPS4Y1", "DDX3Y", "UTY", "USP9Y", "EIF1AY", "KDM5D", "ZFY", "NLGN4Y")

# --- 1. Load -----------------------------------------------------------------

samples <- read_sample_sheet()

per_sample <- lapply(seq_len(nrow(samples)), function(i) {
  s <- samples[i, ]
  m <- read_counts_h5(s$h5_path, s$sample_id)
  message(sprintf("  %-7s %6s cells", s$sample_id, fmt_n(ncol(m))))

  # pseudobulk of sex genes (CPM over all cells of the sample)
  lib_size <- sum(m)
  y_present <- intersect(Y_GENES, rownames(m))
  sex <- data.frame(
    sample_id  = s$sample_id,
    xist_cpm   = sum(m["XIST", ]) / lib_size * 1e6,
    chrY_cpm   = sum(m[y_present, ]) / lib_size * 1e6,
    frac_cells_xist = mean(m["XIST", ] > 0),
    frac_cells_chrY = mean(Matrix::colSums(m[y_present, , drop = FALSE]) > 0),
    # common homozygous deletion alleles: present/absent per donor
    gstm1_cpm  = sum(m["GSTM1", ]) / lib_size * 1e6,
    gstt2b_cpm = sum(m["GSTT2B", ]) / lib_size * 1e6
  )

  obj <- CreateSeuratObject(m, project = s$sample_id, min.cells = 0, min.features = 0)
  for (col in setdiff(names(s), "h5_path")) obj[[col]] <- s[[col]]
  list(obj = obj, sex = sex,
       cr = cbind(sample_id = s$sample_id, read_cellranger_metrics(s$h5_path)))
})
names(per_sample) <- samples$sample_id

# --- 2. Compute per-cell QC --------------------------------------------------

add_qc <- function(obj) {
  obj[["percent_mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj[["percent_ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL][0-9]")
  obj[["log10_genes_per_umi"]] <- log10(obj$nFeature_RNA) / log10(obj$nCount_RNA)
  obj
}

build <- function(ids) {
  objs <- lapply(per_sample[ids], `[[`, "obj")
  merged <- if (length(objs) > 1) merge(objs[[1]], objs[-1]) else objs[[1]]
  add_qc(merged)
}

atlas  <- build(samples$sample_id[samples$cohort == "atlas"])
col2a1 <- build(samples$sample_id[samples$cohort == "col2a1"])

cell_qc <- rbind(atlas[[]], col2a1[[]])
cell_qc$barcode <- rownames(cell_qc)
cell_qc <- cell_qc[, c("barcode", "sample_id", "cohort", "donor", "condition",
                       "treatment", "library", "nCount_RNA", "nFeature_RNA",
                       "percent_mt", "percent_ribo", "log10_genes_per_umi")]

# --- 3. Per-sample summary incl. sex check ------------------------------------

sex <- do.call(rbind, lapply(per_sample, `[[`, "sex"))
sex$sex_call <- ifelse(sex$xist_cpm > sex$chrY_cpm, "female", "male")
sex <- merge(sex, samples[, c("sample_id", "sex")], by = "sample_id")
sex$sex_match <- sex$sex_call == sex$sex

cr <- do.call(rbind, lapply(per_sample, `[[`, "cr"))

summ <- do.call(rbind, lapply(split(cell_qc, cell_qc$sample_id), function(d) data.frame(
  sample_id     = d$sample_id[1],
  n_cells       = nrow(d),
  median_umi    = stats::median(d$nCount_RNA),
  median_genes  = stats::median(d$nFeature_RNA),
  median_pct_mt = stats::median(d$percent_mt),
  p90_pct_mt    = stats::quantile(d$percent_mt, 0.9, names = FALSE),
  median_pct_ribo = stats::median(d$percent_ribo)
)))
summ <- merge(merge(samples[, c("sample_id", "cohort", "donor", "condition",
                                "treatment", "library")], summ, by = "sample_id"),
              sex[, c("sample_id", "xist_cpm", "chrY_cpm", "gstm1_cpm", "gstt2b_cpm",
                      "sex", "sex_call", "sex_match")],
              by = "sample_id")
summ <- merge(summ, cr, by = "sample_id", all.x = TRUE)
summ <- summ[match(samples$sample_id, summ$sample_id), ]

if (!all(summ$sex_match)) {
  warning("Sex mismatch: ", paste(summ$sample_id[!summ$sex_match], collapse = ", "))
}

# --- 4. Write ----------------------------------------------------------------

saveRDS(atlas,  file.path(obj_dir, "01_01_atlas_unfiltered.rds"))
saveRDS(col2a1, file.path(obj_dir, "01_01_col2a1_unfiltered.rds"))
data.table::fwrite(cell_qc, file.path(res_dir, "01_01_cell_qc.csv.gz"))
utils::write.csv(summ, file.path(res_dir, "01_01_sample_summary.csv"), row.names = FALSE)
utils::write.csv(sex,  file.path(res_dir, "01_01_identity_genes_pseudobulk.csv"), row.names = FALSE)

message(sprintf("Atlas: %s cells x %s genes | COL2A1: %s cells",
                fmt_n(ncol(atlas)), fmt_n(nrow(atlas)), fmt_n(ncol(col2a1))))
sessionInfo_to_log(STAGE, SCRIPT)
