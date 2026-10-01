# =============================================================================
# 01_05_filter_cells.R
# -----------------------------------------------------------------------------
# Purpose : Remove debris, dying cells and doublets, and build the filtered
#           objects on SoupX-corrected counts.
#           Rule: (1) one gene floor for all samples; (2) mitochondrial cut
#           adaptive per library, bounded; (3) intronic-UMI fraction cut
#           adaptive per library (cells that lost their cytoplasm; they form
#           nucleus-dominated artefact clusters); (4) scDblFinder doublets.
#           No UMI cut driven by the shape of a sample's distribution: MAD
#           cuts per sample or per library removed a low-RNA population in
#           some donors / IGF1 arms only, which would bias the comparisons
#           the study is built on. Low-quality clusters that survive are
#           handled after clustering (stage 02).
# Inputs  : <objects>/01_qc/01_01_{atlas,col2a1}_unfiltered.rds
#           <objects>/01_qc/01_02_soupx_counts.rds
#           <results>/01_qc/01_03_cell_doublets.csv.gz
#           <results>/01_qc/01_04_cell_intronic_fraction.csv.gz
# Outputs : <objects>/01_qc/01_05_{atlas,col2a1}_filtered.rds
#           <results>/01_qc/01_05_thresholds_per_library.csv
#           <results>/01_qc/01_05_filter_summary.csv
#           <results>/01_qc/01_05_cell_qc_status.csv.gz
# Feeds   : Fig S1 (threshold lines, cells retained)
# Params  : params$qc$filter
# Runtime : ~3 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(scuttle)
  library(Matrix)
})

STAGE  <- "01_qc"
SCRIPT <- "01_05_filter_cells"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
p <- params$qc$filter

soupx <- readRDS(file.path(obj_dir, "01_02_soupx_counts.rds"))
dbl   <- data.table::fread(file.path(res_dir, "01_03_cell_doublets.csv.gz"), data.table = FALSE)
dbl   <- stats::setNames(dbl$doublet_class, dbl$barcode)
intr  <- data.table::fread(file.path(res_dir, "01_04_cell_intronic_fraction.csv.gz"), data.table = FALSE)
intr  <- stats::setNames(intr$intronic_fraction, intr$barcode)

# --- 1. Thresholds per library ------------------------------------------------

upper_mad <- function(x) attr(isOutlier(x, nmads = p$nmads, type = "higher"),
                              "thresholds")[["higher"]]

# thresholds are estimated on cells that pass the gene floor, so debris does
# not inflate the MAD
thresholds_for <- function(md) {
  ok <- md$nFeature_RNA >= p$min_genes
  hi_mt <- upper_mad(md$percent_mt[ok])
  hi_in <- upper_mad(md$intronic_fraction[ok])
  data.frame(min_genes = p$min_genes,
             max_mt_adaptive = hi_mt,
             max_mt = min(max(hi_mt, p$mt_threshold_min), p$mt_threshold_max),
             max_intronic_adaptive = hi_in,
             max_intronic = min(max(hi_in, p$intronic_threshold_min), p$intronic_threshold_max))
}

filter_cohort <- function(cohort) {
  o <- JoinLayers(readRDS(file.path(obj_dir, sprintf("01_01_%s_unfiltered.rds", cohort))))
  md <- o[[]]
  md$intronic_fraction <- intr[rownames(md)]
  stopifnot(!anyNA(md$intronic_fraction))
  th <- do.call(rbind, lapply(split(md, md$library), function(d)
    cbind(library = d$library[1], thresholds_for(d))))
  t_cell <- th[match(md$library, th$library), ]

  low_q   <- md$nFeature_RNA < t_cell$min_genes
  high_mt <- md$percent_mt > t_cell$max_mt
  high_in <- md$intronic_fraction > t_cell$max_intronic
  doublet <- dbl[rownames(md)] == "doublet"
  stopifnot(!anyNA(doublet))

  # attribution in a fixed order, so each removed cell counts once
  status <- ifelse(low_q, "low_quality",
            ifelse(high_mt, "high_mito",
            ifelse(high_in, "high_intronic",
            ifelse(doublet & p$remove_doublets, "doublet", "kept"))))

  keep <- rownames(md)[status == "kept"]

  # SoupX-corrected counts of the kept cells, genes seen in >= min_cells_per_gene
  counts <- do.call(cbind, lapply(soupx[unique(md$library)], function(m)
    m[, intersect(colnames(m), keep), drop = FALSE]))
  counts <- counts[, keep]
  counts <- counts[Matrix::rowSums(counts > 0) >= params$qc$min_cells_per_gene, ]

  meta <- md[keep, setdiff(colnames(md), c("orig.ident", "nCount_RNA", "nFeature_RNA"))]
  meta$nCount_raw   <- md[keep, "nCount_RNA"]
  meta$nFeature_raw <- md[keep, "nFeature_RNA"]
  f <- CreateSeuratObject(counts, meta.data = meta, min.cells = 0, min.features = 0)
  f[["percent_mt"]] <- PercentageFeatureSet(f, pattern = "^MT-")   # after SoupX

  saveRDS(f, file.path(obj_dir, sprintf("01_05_%s_filtered.rds", cohort)))
  message(sprintf("  %-7s kept %s of %s cells, %s genes", cohort, fmt_n(ncol(f)),
                  fmt_n(nrow(md)), fmt_n(nrow(f))))

  list(th = th,
       status = data.frame(barcode = rownames(md), sample_id = md$sample_id,
                           library = md$library, qc_status = status))
}

res <- lapply(c("atlas", "col2a1"), filter_cohort)
th     <- do.call(rbind, lapply(res, `[[`, "th"))
status <- do.call(rbind, lapply(res, `[[`, "status"))

summ <- as.data.frame.matrix(table(status$sample_id, status$qc_status))
summ <- cbind(sample_id = rownames(summ), n_before = rowSums(summ), summ)
summ$frac_kept <- summ$kept / summ$n_before

# --- 2. Write ----------------------------------------------------------------

utils::write.csv(th,   file.path(res_dir, "01_05_thresholds_per_library.csv"), row.names = FALSE)
utils::write.csv(summ, file.path(res_dir, "01_05_filter_summary.csv"), row.names = FALSE)
data.table::fwrite(status, file.path(res_dir, "01_05_cell_qc_status.csv.gz"))
sessionInfo_to_log(STAGE, SCRIPT)
