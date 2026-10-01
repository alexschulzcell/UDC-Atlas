# =============================================================================
# 04_02_check_label_markers.R
# -----------------------------------------------------------------------------
# Purpose : Label check. A transferred reference label is only taken as
#           evidence for a cell identity if the cells carry the genes that define
#           that label in its own reference.
#           (1) Markers per label, from the reference itself: label vs all other
#               labels (presto Wilcoxon), detected in >= marker_min_pct_in % of the
#               label's cells, >= marker_min_pct_diff points above and in <=
#               marker_max_pct_out % of the other cells; top n_markers by log fold
#               change. Excluded: genes detected in >= ubiquitous_min_pct % of the
#               cells of >= ubiquitous_min_refs other references or in >=
#               atlas_ubiquitous_min_pct % of the atlas cells of every condition
#               (housekeeping-like),
#               mitochondrial and genotype genes (chrY, XIST/TSIX, HLA).
#           (2) Per donor x condition x transferred label (depth-controlled atlas
#               cells): recovery = mean over the label's markers of
#               (% atlas - % other reference cells) / (% label cells - % other
#               reference cells), clipped to [0, 1], for the assigned label
#               and, as background, for the marker sets of all other labels of
#               the same reference in the same cells; rank of the assigned label.
#           The kidney reference is the positive control (PEC identity of
#           undifferentiated UDCs, Fig 2). Descriptive; no tests.
# Inputs  : <objects>/00_references/00_0*_<ref>_mapref.rds, 00_04_kidney_singler.rds
#           <objects>/02_atlas/02_02_atlas_clustered.rds      (log-normalised data)
#           <results>/02_atlas/02_07_cell_fates.csv.gz, 02_01_embeddings.csv.gz
#           <results>/02_atlas/02_03_mapping_<ref>_cells.csv.gz
# Outputs : <results>/04_lineage_fidelity/04_02_reference_label_markers.csv
#           <results>/04_lineage_fidelity/04_02_label_check.csv
#           <results>/04_lineage_fidelity/04_02_label_check_genes.csv
#           <results>/04_lineage_fidelity/04_02_kidney_fine_label_check.csv  (KPMP fine labels,
#               undiff cells per donor and donor x fate; SingleR reference 00_04), + _genes.csv
# Feeds   : Fig 2F (kidney fine labels), Fig 3C, Fig 4C
# Params  : params$lineage_fidelity$label_check, params$annotation$references
# Runtime : ~10 min, ~6 GB RAM
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "04_lineage_fidelity"
SCRIPT <- "04_02_check_label_markers"
res_dir <- out_dir("results", STAGE)
p  <- params$lineage_fidelity$label_check
pa <- params$annotation$references
atl <- file.path(paths$results, "02_atlas")
rd <- function(f) data.table::fread(file.path(atl, f), data.table = FALSE)
ref_path <- function(f) file.path(paths$objects, sub("^objects:", "", f))
# label-check functions: R/label_check.R (stand-alone, reusable)
pct_by <- detection_pct
top_markers <- function(w, drop) select_label_markers(w, drop, p$n_markers, p$min_markers)
candidates <- function(x, lab) label_marker_candidates(x, lab, p$marker_min_pct_in, p$marker_min_pct_diff,
                                                        p$marker_max_pct_out, p$marker_max_padj)
recovery <- label_recovery

# --- 1. Atlas cells (depth-controlled) ----------------------------------------

cells <- rd("02_07_cell_fates.csv.gz")
emb   <- rd("02_01_embeddings.csv.gz")
cells$nFeature_RNA <- emb$nFeature_RNA[match(cells$barcode, emb$barcode)]
cells$depth_ok <- cells$nFeature_RNA / ave(cells$nFeature_RNA, cells$condition, FUN = stats::median) >=
  params$lineage_fidelity$depth_control_min_rel_genes
cells <- cells[cells$depth_ok, c("barcode", "donor", "condition")]

atlas <- readRDS(file.path(paths$objects, "02_atlas", "02_02_atlas_clustered.rds"))
atlas <- JoinLayers(DietSeurat(atlas, layers = "data", dimreducs = NULL, graphs = NULL))
cells <- cells[cells$barcode %in% colnames(atlas), ]
atlas_genes <- rownames(atlas)
excluded <- unique(c(genotype_genes(atlas_genes), grep("^MT-", atlas_genes, value = TRUE)))
# genes detected in >= atlas_ubiquitous_min_pct % of the atlas cells of every condition cannot
# tell identities apart; they are dropped as markers. Needed because the detection of some
# multi-mapping housekeeping genes (EEF1G, NME2, ATP6V0C) depends on each study's annotation.
cond_pct <- sapply(split(cells$barcode, cells$condition), function(b)
  100 * Matrix::rowMeans(LayerData(atlas, layer = "data")[, b, drop = FALSE] > 0))
atlas_ubiq <- rownames(cond_pct)[apply(cond_pct, 1, min) >= p$atlas_ubiquitous_min_pct]
message(sprintf("  %d genes ubiquitous in the atlas excluded", length(atlas_ubiq)))
excluded <- union(excluded, atlas_ubiq); rm(cond_pct)

# --- 2. References: candidate markers and overall detection -------------------

refs <- list()
for (r in p$references) {
  message("== reference ", r)
  ref <- readRDS(ref_path(pa[[r]]$mapref))
  lab <- as.character(ref[[pa[[r]]$mapref_label]][, 1])
  set.seed(params$seed)
  keep <- unlist(lapply(split(seq_along(lab), lab), function(i)
    if (length(i) > p$ref_max_cells_per_label) sample(i, p$ref_max_cells_per_label) else i))
  xr <- LayerData(ref, layer = "data")[, keep, drop = FALSE]
  lab <- lab[keep]; rm(ref); invisible(gc())
  xr <- xr[intersect(rownames(xr), setdiff(atlas_genes, excluded)), , drop = FALSE]
  w <- candidates(xr, lab)
  refs[[r]] <- list(w = w, overall = 100 * Matrix::rowMeans(xr > 0),
                    label_pct = pct_by(xr[unique(w$feature), , drop = FALSE], lab))
  rm(xr); invisible(gc())
}
# housekeeping-like for reference r: detected in >= ubiquitous_min_pct % of the cells of
# >= ubiquitous_min_refs OTHER references (a gene present in most cells of other tissues cannot define a label;
# judged on the other references so that a shallow reference does not hide it)
ubiq_for <- lapply(stats::setNames(names(refs), names(refs)), function(r) {
  o <- refs[names(refs) != r]
  hits <- table(unlist(lapply(o, function(z) names(z$overall)[z$overall >= p$ubiquitous_min_pct])))
  g <- names(hits)[hits >= p$ubiquitous_min_refs]
  message(sprintf("  %-18s %d ubiquitous genes excluded", r, length(g))); g
})

# --- 3. Markers and recovery per reference -------------------------------------

mk_rows <- list(); chk_rows <- list(); gene_rows <- list()
for (r in p$references) {
  mk <- top_markers(refs[[r]]$w, ubiq_for[[r]])
  mk$reference <- r
  mk_rows[[r]] <- mk[, c("reference", "group", "feature", "logFC", "auc", "pct_in", "pct_out", "padj")]
  ref_pct <- refs[[r]]$label_pct

  m <- rd(sprintf("02_03_mapping_%s_cells.csv.gz", r))
  m <- merge(cells, m[, c("barcode", "label")], by = "barcode")
  m$unit <- paste(m$donor, m$condition, m$label, sep = "|")
  n_unit <- table(m$unit)
  m <- m[m$unit %in% names(n_unit)[n_unit >= p$min_cells_unit], ]
  genes <- unique(mk$feature)
  atl_pct <- pct_by(LayerData(atlas, layer = "data")[genes, m$barcode, drop = FALSE], m$unit)

  sets <- split(mk$feature, mk$group)
  rec <- recovery(atl_pct, mk)                   # units x marker sets
  key <- do.call(rbind, strsplit(rownames(rec), "|", fixed = TRUE))
  unit_n <- table(paste(m$donor, m$condition))
  own <- ifelse(key[, 3] %in% colnames(rec), rec[cbind(seq_len(nrow(rec)), match(key[, 3], colnames(rec)))], NA)
  bg <- t(vapply(seq_len(nrow(rec)), function(i) {
    o <- rec[i, colnames(rec) != key[i, 3]]
    c(stats::median(o), max(o), sum(rec[i, ] > own[i]) + 1)
  }, numeric(3)))
  chk_rows[[r]] <- data.frame(
    reference = r, donor = key[, 1], condition = key[, 2], label = key[, 3],
    n_cells = as.vector(n_unit[rownames(rec)]),
    frac_of_unit = as.vector(n_unit[rownames(rec)]) / as.vector(unit_n[paste(key[, 1], key[, 2])]),
    n_markers = as.vector(lengths(sets)[key[, 3]]),
    recovery = 100 * own, background_median = 100 * bg[, 1], background_max = 100 * bg[, 2],
    rank_of_own = ifelse(is.na(own), NA, bg[, 3]), n_label_sets = ncol(rec),
    best_marker_label = colnames(rec)[apply(rec, 1, which.max)],
    best_recovery = 100 * apply(rec, 1, max), row.names = NULL)

  gene_rows[[r]] <- do.call(rbind, lapply(rownames(rec), function(u) {   # source data per gene
    l <- strsplit(u, "|", fixed = TRUE)[[1]]
    g <- sets[[l[3]]]; if (is.null(g)) return(NULL)
    data.frame(reference = r, donor = l[1], condition = l[2], label = l[3], gene = g,
               pct_reference = ref_pct[g, l[3]], pct_atlas = atl_pct[g, u], row.names = NULL)
  }))
}
# --- 4. Kidney fine labels (SingleR reference, label.fine; Fig 2F) --------------
# The main-level mapping label "proximal tubule" pools mature PT with VCAM1+ PT; the fine
# labels separate them. Undifferentiated cells per donor (and donor x fate), all fine labels.
kf <- readRDS(ref_path(pa$kidney$file))
lab <- as.character(SummarizedExperiment::colData(kf)[[pa$kidney$label]])
set.seed(params$seed)
keep <- unlist(lapply(split(seq_along(lab), lab), function(i)
  if (length(i) > p$ref_max_cells_per_label) sample(i, p$ref_max_cells_per_label) else i))
xr <- SingleCellExperiment::logcounts(kf)[, keep, drop = FALSE]; lab <- lab[keep]; rm(kf); invisible(gc())
xr <- xr[intersect(rownames(xr), setdiff(atlas_genes, excluded)), , drop = FALSE]
mkf <- top_markers(candidates(xr, lab), ubiq_for[["kidney"]])
setsf <- split(mkf$feature, mkf$group)
ref_pct <- pct_by(xr[unique(mkf$feature), , drop = FALSE], lab); rm(xr)
fates <- rd("02_07_cell_fates.csv.gz")
u <- merge(cells[cells$condition == "undiff", ], fates[fates$fate_class == "fate", c("barcode", "fate")])
units <- c(split(u$barcode, u$donor), split(u$barcode, paste(u$donor, u$fate, sep = "|")))
units <- units[lengths(units) >= p$min_cells_unit]
atl_pct <- sapply(units, function(b) 100 * Matrix::rowMeans(
  LayerData(atlas, layer = "data")[unique(mkf$feature), b, drop = FALSE] > 0))
recf <- recovery(atl_pct, mkf)
kid_fine <- do.call(rbind, lapply(colnames(recf), function(l) {
  o <- recf[, colnames(recf) != l, drop = FALSE]
  key <- strsplit(rownames(recf), "|", fixed = TRUE)
  data.frame(reference = "kidney_fine", donor = vapply(key, `[`, "", 1),
             fate = vapply(key, function(k) if (length(k) > 1) k[2] else "all", ""),
             label = l, n_cells = lengths(units)[rownames(recf)], n_markers = length(setsf[[l]]),
             recovery = 100 * recf[, l], background_median = 100 * apply(o, 1, stats::median),
             row.names = NULL)
}))
kid_fine_genes <- do.call(rbind, lapply(colnames(atl_pct), function(u)
  data.frame(unit = u, label = mkf$group, gene = mkf$feature, pct_label = mkf$pct_in,
             pct_other = mkf$pct_out, pct_atlas = atl_pct[mkf$feature, u], row.names = NULL)))
mkf$reference <- "kidney_fine"
mk_rows[["kidney_fine"]] <- mkf[, c("reference", "group", "feature", "logFC", "auc", "pct_in", "pct_out", "padj")]
rm(atlas); invisible(gc())

# --- 5. Write ----------------------------------------------------------------

markers <- do.call(rbind, mk_rows); names(markers)[2:3] <- c("label", "gene")
check   <- do.call(rbind, chk_rows)
utils::write.csv(markers, file.path(res_dir, "04_02_reference_label_markers.csv"), row.names = FALSE)
utils::write.csv(check, file.path(res_dir, "04_02_label_check.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, gene_rows), file.path(res_dir, "04_02_label_check_genes.csv"), row.names = FALSE)
utils::write.csv(kid_fine, file.path(res_dir, "04_02_kidney_fine_label_check.csv"), row.names = FALSE)
utils::write.csv(kid_fine_genes, file.path(res_dir, "04_02_kidney_fine_label_check_genes.csv"), row.names = FALSE)
message(sprintf("  %d reference labels with markers, %d scored units", nrow(unique(markers[, 1:2])), nrow(check)))
sessionInfo_to_log(STAGE, SCRIPT)
