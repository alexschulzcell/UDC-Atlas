# =============================================================================
# 03_01_characterise_undiff.R
# -----------------------------------------------------------------------------
# Purpose : Describe the identity of undifferentiated UDCs: (1) marker panels
#           (ISCT/MSC, PEC, tubule, podocyte, urothelium, epithelial/EMT,
#           pluripotency) per fate and per donor; (2) an origin scorecard, i.e.
#           how well the cells are represented by each reference (Seurat
#           mapping score), depth-controlled and on all cells; (3) the
#           kidney identity in detail (SingleR relative scores per fate and
#           Seurat kidney labels per donor); (4) module scores per fate.
#           Descriptive only.
# Inputs  : <results>/02_atlas/02_07_cell_fates.csv.gz
#           <objects>/02_atlas/02_05_undiff_states.rds
#           <results>/02_atlas/02_01_embeddings.csv.gz
#           <results>/02_atlas/02_03_mapping_<ref>_cells.csv.gz
#           <results>/02_atlas/02_03_singler_kidney_scores.csv.gz
#           <results>/02_atlas/02_04_module_scores_cells.csv.gz
# Outputs : <results>/03_undiff_identity/03_01_markers_by_fate.csv
#           <results>/03_undiff_identity/03_01_markers_by_donor.csv
#           <results>/03_undiff_identity/03_01_origin_scorecard.csv
#           <results>/03_undiff_identity/03_01_kidney_singler_by_fate.csv
#           <results>/03_undiff_identity/03_01_kidney_labels_by_donor.csv
#           <results>/03_undiff_identity/03_01_modules_by_fate.csv
#           <results>/03_undiff_identity/03_01_undiff_cells.csv.gz   (UMAP, fate, donor)
# Feeds   : Fig 2
# Params  : params$undiff_identity
# Runtime : ~3 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "03_undiff_identity"
SCRIPT <- "03_01_characterise_undiff"
res_dir <- out_dir("results", STAGE)
p <- params$undiff_identity
atl <- file.path(paths$results, "02_atlas")
rd <- function(f) data.table::fread(file.path(atl, f), data.table = FALSE)
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
fate_class <- vapply(cfg$fates, `[[`, "", "class")

cells <- rd("02_07_cell_fates.csv.gz")
cells <- cells[cells$condition == "undiff", ]
emb   <- rd("02_01_embeddings.csv.gz")
cells$nFeature_RNA <- emb$nFeature_RNA[match(cells$barcode, emb$barcode)]
cells$rel_genes <- cells$nFeature_RNA / stats::median(cells$nFeature_RNA)
cells$depth_ok  <- cells$rel_genes >= p$depth_control_min_rel_genes
cells$is_fate   <- fate_class[cells$fate] != "low_complexity"

# --- 1. Marker panels --------------------------------------------------------

o <- readRDS(file.path(paths$objects, "02_atlas", "02_05_undiff_states.rds"))
genes <- unique(unlist(p$marker_groups))
group_of <- stats::setNames(rep(names(p$marker_groups), lengths(p$marker_groups)),
                            unlist(p$marker_groups))
present <- intersect(genes, rownames(o))
X <- LayerData(o, layer = "data")[present, cells$barcode, drop = FALSE]

# per unit (fate or donor) over the selected cells
summarise_markers <- function(by, keep = rep(TRUE, nrow(cells))) {
  do.call(rbind, lapply(split(which(keep), by[keep]), function(ix) data.frame(
    unit = by[ix[1]], gene = present,
    group = unname(group_of[present]),
    pct_expressing = 100 * Matrix::rowMeans(X[, ix, drop = FALSE] > 0),
    mean_log_expr = Matrix::rowMeans(X[, ix, drop = FALSE]),
    n_cells = length(ix))))
}
mk_fate  <- summarise_markers(cells$fate, keep = cells$is_fate)
mk_donor <- summarise_markers(cells$donor)
not_measurable <- setdiff(genes, present)

# --- 2. Origin scorecard -----------------------------------------------------

score_rows <- list(); kid_lab <- NULL
for (r in p$origin_references) {
  m <- rd(sprintf("02_03_mapping_%s_cells.csv.gz", r))
  m <- merge(cells[, c("barcode", "donor", "depth_ok", "is_fate")], m, by = "barcode")
  for (set in c("depth_controlled", "all_cells")) {
    d <- if (set == "depth_controlled") m[m$depth_ok, ] else m
    for (dn in sort(unique(d$donor))) {
      x <- d$mapping_score[d$donor == dn]
      score_rows[[paste(r, set, dn)]] <- data.frame(
        reference = r, set = set, donor = dn, n_cells = length(x),
        median_mapping_score = stats::median(x),
        q25 = stats::quantile(x, 0.25, names = FALSE), q75 = stats::quantile(x, 0.75, names = FALSE),
        frac_mapping_ok = mean(x >= p$mapping_score_ok))
    }
  }
  if (r == "kidney") {
    d <- m[m$depth_ok, ]
    kid_lab <- as.data.frame(table(donor = d$donor, label = d$label))
    kid_lab$frac <- kid_lab$Freq / ave(kid_lab$Freq, kid_lab$donor, FUN = sum)
  }
}
scorecard <- do.call(rbind, score_rows)

# --- 3. Kidney SingleR, relative scores per fate --------------------------------

ks <- rd("02_03_singler_kidney_scores.csv.gz")
ks <- ks[match(cells$barcode, ks$barcode), ]
labs <- setdiff(colnames(ks), "barcode")
rel <- as.matrix(ks[, labs]) - rowMeans(as.matrix(ks[, labs]))      # centred per cell
keep <- cells$is_fate & cells$depth_ok
kid_fate <- do.call(rbind, lapply(split(which(keep), cells$fate[keep]), function(ix) data.frame(
  fate = cells$fate[ix[1]], label = labs, mean_relative_score = colMeans(rel[ix, , drop = FALSE]),
  n_cells = length(ix))))

# --- 4. Modules per fate -----------------------------------------------------------

mods <- data.table::fread(file.path(atl, "02_04_module_scores_cells.csv.gz"), data.table = FALSE)
mods <- mods[match(cells$barcode, mods$barcode), c("barcode", p$modules)]
Z <- scale(mods[, p$modules])                                       # z across undiff cells
mod_fate <- do.call(rbind, lapply(split(which(cells$is_fate), cells$fate[cells$is_fate]), function(ix)
  data.frame(fate = cells$fate[ix[1]], module = p$modules, mean_z = colMeans(Z[ix, , drop = FALSE]))))

# --- 5. Write ----------------------------------------------------------------

utils::write.csv(mk_fate, file.path(res_dir, "03_01_markers_by_fate.csv"), row.names = FALSE)
utils::write.csv(mk_donor, file.path(res_dir, "03_01_markers_by_donor.csv"), row.names = FALSE)
utils::write.csv(scorecard, file.path(res_dir, "03_01_origin_scorecard.csv"), row.names = FALSE)
utils::write.csv(kid_fate, file.path(res_dir, "03_01_kidney_singler_by_fate.csv"), row.names = FALSE)
utils::write.csv(kid_lab, file.path(res_dir, "03_01_kidney_labels_by_donor.csv"), row.names = FALSE)
utils::write.csv(mod_fate, file.path(res_dir, "03_01_modules_by_fate.csv"), row.names = FALSE)
data.table::fwrite(cells[, c("barcode", "donor", "state", "fate", "is_fate", "depth_ok",
                             "umap_cond_1", "umap_cond_2")],
                   file.path(res_dir, "03_01_undiff_cells.csv.gz"))
if (length(not_measurable))
  message("  not measurable (filtered, < 3 cells in atlas): ", paste(not_measurable, collapse = ", "))
sessionInfo_to_log(STAGE, SCRIPT)
