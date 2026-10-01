# =============================================================================
# 04_01_quantify_lineage_shift.R
# -----------------------------------------------------------------------------
# Purpose : Quantify how chondrogenic and osteogenic induction moves UDCs
#           relative to the undifferentiated state of the same donor:
#           (1) reference label shares and prediction scores (limb, bone-marrow
#               MSC, cartilage), (2) representation by each reference (mapping
#               score), (3) intended vs. drift module scores, (4) detection of
#               canonical lineage markers and response markers (e.g. fibrous-matrix
#               proteoglycans). Everything per donor x condition on
#               depth-controlled cells, paired against undiff (n = 4).
#               Descriptive; no tests.
# Inputs  : <results>/02_atlas/02_07_cell_fates.csv.gz
#           <results>/02_atlas/02_01_embeddings.csv.gz
#           <results>/02_atlas/02_03_mapping_<ref>_cells.csv.gz
#           <results>/02_atlas/02_04_module_scores_cells.csv.gz
#           <objects>/02_atlas/02_05_<condition>_states.rds   (counts)
# Outputs : <results>/04_lineage_fidelity/04_01_reference_labels.csv
#           <results>/04_lineage_fidelity/04_01_reference_representation.csv
#           <results>/04_lineage_fidelity/04_01_modules.csv
#           <results>/04_lineage_fidelity/04_01_markers.csv
#           <results>/04_lineage_fidelity/04_01_fidelity_scorecard.csv
#           <results>/04_lineage_fidelity/04_01_cells.csv.gz   (cell -> condition UMAP,
#                                                              ref UMAPs, depth flag)
# Feeds   : Fig 3, Fig 4
# Params  : params$lineage_fidelity
# Runtime : ~5 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "04_lineage_fidelity"
SCRIPT <- "04_01_quantify_lineage_shift"
res_dir <- out_dir("results", STAGE)
p <- params$lineage_fidelity
atl <- file.path(paths$results, "02_atlas")
rd <- function(f) data.table::fread(file.path(atl, f), data.table = FALSE)

cells <- rd("02_07_cell_fates.csv.gz")
emb   <- rd("02_01_embeddings.csv.gz")
cells$nFeature_RNA <- emb$nFeature_RNA[match(cells$barcode, emb$barcode)]
cells$rel_genes <- cells$nFeature_RNA / ave(cells$nFeature_RNA, cells$condition, FUN = stats::median)
cells$depth_ok  <- cells$rel_genes >= p$depth_control_min_rel_genes
keep <- cells[cells$depth_ok, ]
units <- unique(keep[, c("donor", "condition")])

paired_delta <- function(df, value, by) {
  base <- df[df$condition == "undiff", c("donor", by, value)]
  names(base)[names(base) == value] <- "undiff_value"
  out <- merge(df, base, by = c("donor", by), all.x = TRUE)
  out$delta_vs_undiff <- out[[value]] - out$undiff_value
  out
}

# --- 1. Reference labels and prediction scores ----------------------------------

coarse <- params$annotation$references$limb_zhang2023$coarse_groups
coarse_of <- stats::setNames(rep(names(coarse), lengths(coarse)), unlist(coarse))

lab_rows <- list(); rep_rows <- list(); ref_umaps <- list()
for (r in p$references) {
  m <- rd(sprintf("02_03_mapping_%s_cells.csv.gz", r))
  ref_umaps[[r]] <- stats::setNames(m[, c("barcode", "ref_umap_1", "ref_umap_2")],
                                    c("barcode", paste0(r, "_umap_1"), paste0(r, "_umap_2")))
  m <- merge(keep[, c("barcode", "donor", "condition")], m, by = "barcode")
  pred_cols <- grep("^pred_", names(m), value = TRUE)
  labels <- sub("^pred_", "", pred_cols)
  for (i in seq_len(nrow(units))) {
    d <- m[m$donor == units$donor[i] & m$condition == units$condition[i], ]
    lab_rows[[paste(r, i)]] <- data.frame(
      reference = r, donor = units$donor[i], condition = units$condition[i], label = labels,
      frac_labelled = vapply(labels, function(l) mean(d$label == l), 1),
      mean_prediction = colMeans(d[, pred_cols, drop = FALSE]), n_cells = nrow(d))
    rep_rows[[paste(r, i)]] <- data.frame(
      reference = r, donor = units$donor[i], condition = units$condition[i],
      median_mapping_score = stats::median(d$mapping_score),
      frac_represented = mean(d$mapping_score >= p$mapping_score_ok), n_cells = nrow(d))
  }
}
labels_tab <- do.call(rbind, lab_rows)
labels_tab$limb_group <- ifelse(labels_tab$reference == "limb_zhang2023",
                                coarse_of[labels_tab$label], NA)
labels_tab <- paired_delta(labels_tab, "frac_labelled", c("reference", "label"))
repr_tab <- paired_delta(do.call(rbind, rep_rows), "frac_represented", "reference")

# limb coarse groups (sum of label shares)
lg <- labels_tab[labels_tab$reference == "limb_zhang2023", ]
limb_groups <- aggregate(frac_labelled ~ donor + condition + limb_group, lg, sum)
limb_groups <- paired_delta(limb_groups, "frac_labelled", "limb_group")

# --- 2. Modules -------------------------------------------------------------------

mods <- rd("02_04_module_scores_cells.csv.gz")
mod_names <- unique(unlist(lapply(p$lineages, function(x) c(x$intended_modules, x$drift_modules))))
mm <- merge(keep[, c("barcode", "donor", "condition")], mods[, c("barcode", mod_names)], by = "barcode")
mod_tab <- do.call(rbind, lapply(split(mm, list(mm$donor, mm$condition), drop = TRUE), function(d)
  data.frame(donor = d$donor[1], condition = d$condition[1], module = mod_names,
             mean_score = colMeans(d[, mod_names, drop = FALSE]))))
mod_tab <- paired_delta(mod_tab, "mean_score", "module")
mod_tab$lineage_role <- vapply(mod_tab$module, function(mn) {
  r <- unlist(lapply(names(p$lineages), function(l) c(
    if (mn %in% p$lineages[[l]]$intended_modules) paste0(l, ":intended"),
    if (mn %in% p$lineages[[l]]$drift_modules) paste0(l, ":drift"))))
  paste(r, collapse = ";") }, "")

# --- 3. Canonical markers ------------------------------------------------------------

marker_genes <- unique(unlist(lapply(p$lineages, function(L) c(L$markers, L$response_markers))))
mk_rows <- list()
for (cond in names(PAL_CONDITION)) {
  o <- readRDS(file.path(paths$objects, "02_atlas", sprintf("02_05_%s_states.rds", cond)))
  cnt <- LayerData(o, layer = "counts")
  g <- intersect(marker_genes, rownames(cnt))
  kc <- keep$barcode[keep$condition == cond]
  for (dn in sort(unique(keep$donor))) {
    ix <- intersect(kc[keep$donor[keep$condition == cond] == dn], colnames(cnt))
    sub <- cnt[, ix, drop = FALSE]
    mk_rows[[paste(cond, dn)]] <- data.frame(
      donor = dn, condition = cond, gene = marker_genes,
      pct_expressing = 100 * vapply(marker_genes, function(x)
        if (x %in% g) mean(sub[x, ] > 0) else 0, 1),
      cpm = vapply(marker_genes, function(x)
        if (x %in% g) sum(sub[x, ]) / sum(sub) * 1e6 else 0, 1),
      measurable = marker_genes %in% g, n_cells = length(ix))
  }
  rm(o, cnt); invisible(gc())
}
mk_tab <- paired_delta(do.call(rbind, mk_rows), "pct_expressing", "gene")

# --- 4. Fidelity scorecard (one row per lineage x metric x donor) -----------------------

score_rows <- list()
for (lin in names(p$lineages)) {
  L <- p$lineages[[lin]]
  for (r in names(L$target_labels)) {
    x <- labels_tab[labels_tab$reference == r & labels_tab$label %in% L$target_labels[[r]] &
                    labels_tab$condition == lin, ]
    s <- aggregate(delta_vs_undiff ~ donor, x, sum)
    score_rows[[paste(lin, r)]] <- data.frame(lineage = lin, metric = paste0("on-target labels: ", r),
                                              donor = s$donor, delta = s$delta_vs_undiff)
  }
  for (kind in c("intended", "drift")) {
    x <- mod_tab[mod_tab$condition == lin & mod_tab$module %in% L[[paste0(kind, "_modules")]], ]
    score_rows[[paste(lin, kind)]] <- data.frame(lineage = lin, metric = paste0("module: ", x$module),
                                                 donor = x$donor, delta = x$delta_vs_undiff)
  }
}
scorecard <- do.call(rbind, score_rows)

# --- 5. Write ------------------------------------------------------------------------

cell_out <- Reduce(function(a, b) merge(a, b, by = "barcode", all.x = TRUE),
                   c(list(cells[, c("barcode", "donor", "condition", "state", "fate",
                                    "umap_cond_1", "umap_cond_2", "depth_ok")]), ref_umaps))
utils::write.csv(labels_tab, file.path(res_dir, "04_01_reference_labels.csv"), row.names = FALSE)
utils::write.csv(limb_groups, file.path(res_dir, "04_01_limb_groups.csv"), row.names = FALSE)
utils::write.csv(repr_tab, file.path(res_dir, "04_01_reference_representation.csv"), row.names = FALSE)
utils::write.csv(mod_tab, file.path(res_dir, "04_01_modules.csv"), row.names = FALSE)
utils::write.csv(mk_tab, file.path(res_dir, "04_01_markers.csv"), row.names = FALSE)
utils::write.csv(scorecard, file.path(res_dir, "04_01_fidelity_scorecard.csv"), row.names = FALSE)
data.table::fwrite(cell_out, file.path(res_dir, "04_01_cells.csv.gz"))
sessionInfo_to_log(STAGE, SCRIPT)
