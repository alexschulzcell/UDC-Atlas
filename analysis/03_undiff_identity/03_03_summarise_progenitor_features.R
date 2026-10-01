# =============================================================================
# 03_03_summarise_progenitor_features.R
# -----------------------------------------------------------------------------
# Purpose : Summarise stem/progenitor-associated features per fate, donor and
#           condition, on depth-controlled fate cells:
#           (1) predicted developmental potential (CytoTRACE 2 score and potency
#           category, from 03_02); (2) the cycling fraction, with a cell counted
#           as cycling only when max(S, G2M score) exceeds a threshold (Seurat's
#           Phase calls S/G2M for any positive score), and MKI67/TOP2A detection
#           as an orthogonal check; (3) ISCT MSC markers (positive and negative),
#           pluripotency transcripts and the CD24/PROM1 pair of renal parietal
#           epithelial progenitors; (4) a depth check of the potency score.
#           Descriptive only: RNA of a surface marker is not the protein, and
#           none of this tests stemness functionally.
# Inputs  : <results>/03_undiff_identity/03_02_cytotrace2_cells.csv.gz
#           <objects>/01_qc/01_06_atlas_clean.rds         (raw counts)
#           <results>/02_atlas/02_01_embeddings.csv.gz      (QC metrics, cell-cycle scores)
#           <results>/02_atlas/02_07_cell_fates.csv.gz      (fates)
# Outputs : <results>/03_undiff_identity/03_03_progenitor_cells.csv.gz
#           <results>/03_undiff_identity/03_03_progenitor_by_unit.csv
#           <results>/03_undiff_identity/03_03_potency_categories.csv
#           <results>/03_undiff_identity/03_03_progenitor_markers.csv
#           <results>/03_undiff_identity/03_03_cytotrace2_depth_check.csv
#           <results>/03_undiff_identity/03_03_cycling_check.csv
# Feeds   : Fig 2 (progenitor features), Fig S4
# Params  : params$progenitor_features
# Runtime : ~3 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "03_undiff_identity"
SCRIPT <- "03_03_summarise_progenitor_features"
res_dir <- out_dir("results", STAGE)
p   <- params$progenitor_features
atl <- file.path(paths$results, "02_atlas")
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
fate_class <- vapply(cfg$fates, `[[`, "", "class")

# --- 1. Load -----------------------------------------------------------------

emb   <- data.table::fread(file.path(atl, "02_01_embeddings.csv.gz"), data.table = FALSE)
fates <- data.table::fread(file.path(atl, "02_07_cell_fates.csv.gz"), data.table = FALSE)
ct    <- data.table::fread(file.path(res_dir, "03_02_cytotrace2_cells.csv.gz"), data.table = FALSE)
cells <- emb[, c("barcode", "sample_id", "donor", "condition", "nCount_RNA", "nFeature_RNA",
                 "S.Score", "G2M.Score")]
cells$fate <- fates$fate[match(cells$barcode, fates$barcode)]
cells$is_fate <- fate_class[cells$fate] != "low_complexity"
cells$rel_genes <- cells$nFeature_RNA / ave(cells$nFeature_RNA, cells$condition, FUN = stats::median)
cells$depth_ok <- cells$rel_genes >= p$depth_control_min_rel_genes
cells$cc_score <- pmax(cells$S.Score, cells$G2M.Score)
cells$cycling <- cells$cc_score > p$cycling_min_score
cells <- merge(cells, ct[, c("barcode", "ct2_score", "ct2_potency", "ct2_score_preknn")],
               by = "barcode", all.x = TRUE, sort = FALSE)
stopifnot(!anyNA(cells$ct2_score))

o <- readRDS(file.path(paths$objects, "01_qc", "01_06_atlas_clean.rds"))
if (length(Layers(o, search = "counts")) > 1) o <- JoinLayers(o)
roles <- c(stats::setNames(rep("isct_positive", length(p$isct_positive)), p$isct_positive),
           stats::setNames(rep("isct_negative", length(p$isct_negative)), p$isct_negative),
           stats::setNames(rep("renal_progenitor", length(p$renal_progenitor_pair)), p$renal_progenitor_pair),
           stats::setNames(rep("pluripotency", length(p$pluripotency)), p$pluripotency),
           stats::setNames(rep("proliferation", length(p$proliferation_markers)), p$proliferation_markers))
genes <- intersect(names(roles), rownames(o))
if (length(setdiff(names(roles), genes))) message("not in the matrix: ", paste(setdiff(names(roles), genes), collapse = ", "))
Cg <- LayerData(o, layer = "counts")[genes, cells$barcode, drop = FALSE]
rm(o); invisible(gc())
X  <- log1p(Matrix::t(Matrix::t(Cg) / cells$nCount_RNA) * 1e4)          # log-normalised, as Seurat

pr <- p$renal_progenitor_pair
cells$cd24_pos  <- as.vector(Cg[pr[1], ] > 0)
cells$prom1_pos <- as.vector(Cg[pr[2], ] > 0)
cells$renal_progenitor_pos <- cells$cd24_pos & cells$prom1_pos
cells$proliferation_marker_pos <- as.vector(Matrix::colSums(Cg[intersect(p$proliferation_markers, genes), , drop = FALSE]) > 0)

# --- 2. Summaries (depth-controlled fate cells) ----------------------------

use <- cells$depth_ok & cells$is_fate
units <- rbind(
  data.frame(level = "condition_donor", fate = "all", i = which(use),
             key = paste(cells$condition, cells$donor)[use]),
  data.frame(level = "condition_donor_fate", fate = cells$fate[use], i = which(use),
             key = paste(cells$condition, cells$donor, cells$fate)[use]),
  data.frame(level = "condition_fate", fate = cells$fate[use], i = which(use),
             key = paste(cells$condition, "all", cells$fate)[use]))
grp <- split(units, paste(units$level, units$key))

by_unit <- do.call(rbind, lapply(grp, function(u) {
  d <- cells[u$i, ]
  data.frame(level = u$level[1], condition = d$condition[1],
             donor = if (u$level[1] == "condition_fate") "all" else d$donor[1],
             fate = u$fate[1], n_cells = nrow(d),
             frac_cycling = mean(d$cycling),
             frac_proliferation_marker = mean(d$proliferation_marker_pos),
             ct2_median = stats::median(d$ct2_score),
             ct2_q25 = unname(stats::quantile(d$ct2_score, 0.25)),
             ct2_q75 = unname(stats::quantile(d$ct2_score, 0.75)),
             frac_cd24 = mean(d$cd24_pos), frac_prom1 = mean(d$prom1_pos),
             frac_renal_progenitor = mean(d$renal_progenitor_pos))
}))
rownames(by_unit) <- NULL

pot_levels <- unlist(p$cytotrace2$potency_levels)
pot <- as.data.frame(table(condition = cells$condition[use], donor = cells$donor[use],
                           potency = factor(cells$ct2_potency[use], levels = pot_levels)))
pot$frac <- pot$Freq / ave(pot$Freq, pot$condition, pot$donor, FUN = sum)

mk <- do.call(rbind, lapply(grp, function(u) {
  ix <- u$i
  data.frame(level = u$level[1], condition = cells$condition[ix[1]],
             donor = if (u$level[1] == "condition_fate") "all" else cells$donor[ix[1]],
             fate = u$fate[1], gene = genes, role = unname(roles[genes]), n_cells = length(ix),
             pct_expressing = 100 * Matrix::rowMeans(Cg[, ix, drop = FALSE] > 0),
             mean_log_expr = Matrix::rowMeans(X[, ix, drop = FALSE]))
}))
rownames(mk) <- NULL

# depth check: does the potency score follow detected genes within a sample?
dc <- do.call(rbind, lapply(split(seq_len(nrow(cells)), cells$sample_id), function(ix) {
  d <- cells[ix, ]; k <- d$depth_ok & d$is_fate
  data.frame(sample_id = d$sample_id[1], condition = d$condition[1], donor = d$donor[1],
             rho_all = stats::cor(d$ct2_score, d$nFeature_RNA, method = "spearman"),
             rho_depth_controlled = stats::cor(d$ct2_score[k], d$nFeature_RNA[k], method = "spearman"),
             rho_preknn_depth_controlled = stats::cor(d$ct2_score_preknn[k], d$nFeature_RNA[k],
                                                      method = "spearman"))
}))

# cycling threshold check: MKI67/TOP2A detection in cells called cycling or not
cyc <- stats::aggregate(proliferation_marker_pos ~ condition + cycling, data = cells[use, ], FUN = mean)
names(cyc)[names(cyc) == "proliferation_marker_pos"] <- "frac_proliferation_marker"
cyc$n_cells <- stats::aggregate(proliferation_marker_pos ~ condition + cycling, data = cells[use, ],
                                FUN = length)$proliferation_marker_pos

print(cyc, digits = 2)
print(by_unit[by_unit$level == "condition_donor",
              c("condition", "donor", "n_cells", "frac_cycling", "frac_proliferation_marker",
                "ct2_median", "frac_renal_progenitor")], digits = 2)
print(dc, digits = 2)

# --- 3. Write ------------------------------------------------------------------

data.table::fwrite(cells[, c("barcode", "sample_id", "donor", "condition", "fate", "is_fate", "nFeature_RNA",
                             "rel_genes", "depth_ok", "cc_score", "cycling", "proliferation_marker_pos",
                             "ct2_score", "ct2_potency", "cd24_pos", "prom1_pos", "renal_progenitor_pos")],
                   file.path(res_dir, "03_03_progenitor_cells.csv.gz"))
utils::write.csv(by_unit, file.path(res_dir, "03_03_progenitor_by_unit.csv"), row.names = FALSE)
utils::write.csv(pot, file.path(res_dir, "03_03_potency_categories.csv"), row.names = FALSE)
utils::write.csv(mk, file.path(res_dir, "03_03_progenitor_markers.csv"), row.names = FALSE)
utils::write.csv(dc, file.path(res_dir, "03_03_cytotrace2_depth_check.csv"), row.names = FALSE)
utils::write.csv(cyc, file.path(res_dir, "03_03_cycling_check.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
