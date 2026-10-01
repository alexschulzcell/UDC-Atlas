# =============================================================================
# R/label_check.R -- label check: does a transferred reference label hold up
#                    against the genes that define it in its own reference?
# -----------------------------------------------------------------------------
# Stand-alone functions; they need only Matrix and presto and can be used with
# any reference and any label transfer (Seurat, SingleR, ...).
#
#   1. label_marker_candidates(): genes that distinguish each label from all
#      other labels of the reference (presto Wilcoxon plus detection cuts).
#   2. select_label_markers(): drop excluded genes (e.g. housekeeping-like or
#      genotype genes) and keep the top genes per label by log fold change.
#   3. detection_pct(): % of cells detecting each gene, per group of query cells.
#   4. label_recovery(): per query unit and label, the mean over the label's
#      markers of (% query - % other reference cells) / (% label cells - %
#      other reference cells), clipped to [0, 1]. 0 = detected no more often
#      than in the reference's other cells; 1 = as often as in the label's cells.
#
# Reading: a falsification test. Values near 0 reject a label; intermediate
# values are compatible with it but do not prove it. Calibrate with a label the
# query cannot carry (in this study a kidney leukocyte label reached 20-25 %).
#
# Minimal example:
#   cand <- label_marker_candidates(ref_logcounts, ref_labels)
#   mk   <- select_label_markers(cand, drop = housekeeping_genes)
#   pct  <- detection_pct(query_logcounts[unique(mk$feature), ], query_units)
#   rec  <- label_recovery(pct, mk)          # units x labels, 0-1
# =============================================================================

# % of cells with a non-zero value, per gene (rows) and group of cells (columns)
detection_pct <- function(x, groups) {
  idx <- split(seq_along(groups), groups)
  sapply(idx, function(i) 100 * Matrix::rowMeans(x[, i, drop = FALSE] > 0))
}

# Candidate markers per label: higher in the label's cells than in all other cells
# of the reference (adjusted p < max_padj), detected in >= min_pct_in % of the label's
# cells, >= min_pct_diff points above and in <= max_pct_out % of the other cells.
label_marker_candidates <- function(ref_data, ref_labels, min_pct_in = 50, min_pct_diff = 20,
                                    max_pct_out = 40, max_padj = 0.01) {
  w <- presto::wilcoxauc(ref_data, ref_labels)
  w[w$logFC > 0 & w$padj < max_padj & w$pct_in >= min_pct_in &
      (w$pct_in - w$pct_out) >= min_pct_diff & w$pct_out <= max_pct_out, ]
}

# Top n_markers per label by log fold change after removing `drop`; labels with fewer
# than min_markers remaining markers are not scored.
select_label_markers <- function(w, drop = character(), n_markers = 30, min_markers = 10) {
  w <- w[!w$feature %in% drop, ]; w <- w[order(w$group, -w$logFC), ]
  mk <- do.call(rbind, lapply(split(w, w$group), function(z) utils::head(z, n_markers)))
  mk[mk$group %in% names(which(table(mk$group) >= min_markers)), ]
}

# Recovery (0-1) of every label's marker set in every query unit.
# query_pct: genes x units (from detection_pct); markers: select_label_markers() output.
label_recovery <- function(query_pct, markers) {
  sets <- split(seq_len(nrow(markers)), markers$group)
  rec <- vapply(names(sets), function(s) {
    z <- markers[sets[[s]], ]
    r <- (query_pct[z$feature, , drop = FALSE] - z$pct_out) / (z$pct_in - z$pct_out)
    colMeans(pmin(pmax(r, 0), 1))
  }, numeric(ncol(query_pct)))
  matrix(rec, nrow = ncol(query_pct), dimnames = list(colnames(query_pct), names(sets)))
}
