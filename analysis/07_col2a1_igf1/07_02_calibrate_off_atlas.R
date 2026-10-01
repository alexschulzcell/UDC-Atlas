# =============================================================================
# 07_02_calibrate_off_atlas.R
# -----------------------------------------------------------------------------
# Purpose : Decide which patient cells lie outside the healthy chondro
#           catalogue ("off-atlas"), with the bar set by healthy donors:
#           (1) leave-one-donor-out calibration: each healthy donor is mapped
#               onto a chondro reference rebuilt from the other three; the
#               threshold is a low quantile of these held-out mapping scores,
#               so donor-specific states (e.g. D3) define "normal novelty";
#           (2) patient cells are re-mapped after down-sampling to atlas depth
#               (the patient run is 2-3x deeper), so off-atlas is not a depth
#               effect;
#           (3) patient cells are mapped onto the whole atlas (all three
#               conditions): does an off-atlas state exist under another
#               condition, or nowhere in the healthy atlas?
#           Labels and mapping scores always come from fate cells only (the
#           low-complexity class is not a fate); reductions are built on
#           all cells, as for the catalogue itself.
#           Descriptive (n = 2 patients, other run): a run or patient effect
#           cannot be separated from disease.
# Inputs  : <objects>/02_atlas/02_05_chondro_states.rds
#           <objects>/02_atlas/02_02_atlas_clustered.rds
#           <results>/02_atlas/02_07_cell_fates.csv.gz
#           <objects>/07_col2a1_igf1/07_01_col2a1_mapped.rds
#           <results>/07_col2a1_igf1/07_01_patient_cell_fates.csv.gz
# Outputs : <results>/07_col2a1_igf1/07_02_loo_calibration_cells.csv.gz
#           <results>/07_col2a1_igf1/07_02_loo_calibration_summary.csv (per donor)
#           <results>/07_col2a1_igf1/07_02_off_atlas_threshold.csv
#           <results>/07_col2a1_igf1/07_02_patient_off_atlas_cells.csv.gz
#           <results>/07_col2a1_igf1/07_02_off_atlas_summary.csv   (donors + samples)
#           <results>/07_col2a1_igf1/07_02_full_atlas_umap_check.csv
# Feeds   : Fig 7b-c; input of 07_03
# Params  : params$col2a1_igf1 (incl. off_atlas), params$annotation$mapping
# Runtime : ~40 min, ~10 GB RAM
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
})

STAGE  <- "07_col2a1_igf1"
SCRIPT <- "07_02_calibrate_off_atlas"
res_dir <- out_dir("results", STAGE)
pc <- params$col2a1_igf1; po <- pc$off_atlas; pm <- params$annotation$mapping
pn <- params$normalisation
dims <- seq_len(pm$dims)
red  <- pc$reference_reduction
options(future.globals.maxSize = Inf)   # see 02_03

fates <- data.table::fread(file.path(paths$results, "02_atlas", "02_07_cell_fates.csv.gz"),
                           data.table = FALSE)

fate_class <- setNames(fates$fate_class, fates$fate)[!duplicated(fates$fate)]

# Fate cells of a reference; reductions and HVGs are kept
fate_cells <- function(ref) {
  hv <- VariableFeatures(ref)
  r <- subset(ref, subset = fate_class != "low_complexity")
  VariableFeatures(r) <- hv
  r
}

# Anchors + label transfer + mapping score, on the fate cells of a reference
map_one <- function(ref, query, refdata) {
  ref <- fate_cells(ref)
  anchors <- FindTransferAnchors(reference = ref, query = query,
                                 normalization.method = "LogNormalize",
                                 features = VariableFeatures(ref),
                                 reference.reduction = red, dims = dims, verbose = FALSE)
  q <- TransferData(anchorset = anchors, refdata = refdata, reference = ref, query = query,
                    k.weight = pm$k_weight, verbose = FALSE)
  q$mapping_score <- MappingScore(anchors = anchors, ndim = pm$dims)[colnames(q)]
  q
}

# --- 1. Leave-one-donor-out calibration on the chondro catalogue --------------

chondro <- readRDS(file.path(paths$objects, "02_atlas",
                             sprintf("02_05_%s_states.rds", pc$reference_condition)))
hvg <- VariableFeatures(chondro)
chondro <- DietSeurat(chondro, layers = c("counts", "data"), dimreducs = c("pca", "harmony"),
                      graphs = NULL)
VariableFeatures(chondro) <- hvg   # reference as used in 07_01
chondro$fate <- fates$fate[match(colnames(chondro), fates$barcode)]
stopifnot(!anyNA(chondro$fate))
chondro$fate_class <- unname(fate_class[chondro$fate])
chondro_median_genes <- median(chondro$nFeature_RNA)

loo <- list()
for (d in sort(unique(chondro$donor))) {
  message("== leave out ", d)
  r <- subset(chondro, subset = donor != d)
  qd <- subset(chondro, subset = donor == d)
  VariableFeatures(r) <- select_hvg(r, pn)
  r <- ScaleData(r, verbose = FALSE)
  r <- RunPCA(r, npcs = pn$n_pcs, seed.use = params$seed, verbose = FALSE)
  r <- RunHarmony(r, group.by.vars = params$integration$key, dims.use = seq_len(pn$n_pcs),
                  reduction.save = "harmony", verbose = FALSE)
  q <- map_one(r, qd, refdata = list(fate = "fate"))
  loo[[d]] <- data.frame(barcode = colnames(q), donor = d, fate = qd$fate,
                         predicted_fate = q$predicted.fate, fate_score = q$predicted.fate.score,
                         mapping_score = q$mapping_score, nFeature_RNA = qd$nFeature_RNA,
                         depth_ok = qd$nFeature_RNA / chondro_median_genes >=
                           pc$depth_control_min_rel_genes)
  rm(r, qd, q); invisible(gc())
}
loo <- do.call(rbind, loo)
loo$fate_class <- unname(fate_class[loo$fate])

# threshold from depth-controlled cells outside the low-complexity class
cal <- loo[loo$depth_ok & loo$fate_class != "low_complexity", ]
thr <- unname(quantile(cal$mapping_score, po$calibration_quantile))
message(sprintf("off-atlas threshold (q%.2f of held-out healthy cells): %.3f",
                po$calibration_quantile, thr))

loo_summ <- do.call(rbind, lapply(split(cal, cal$donor), function(x) data.frame(
  donor = x$donor[1], n_cells = nrow(x), median_mapping_score = median(x$mapping_score),
  frac_off_atlas = mean(x$mapping_score < thr),
  label_accuracy = mean(x$fate == x$predicted_fate))))
print(loo_summ, digits = 3)

# --- 2. Patients: down-sampled to atlas depth, re-mapped onto chondro --------

m01 <- readRDS(file.path(paths$objects, STAGE, "07_01_col2a1_mapped.rds"))
cells <- data.table::fread(file.path(res_dir, "07_01_patient_cell_fates.csv.gz"),
                           data.table = FALSE)

target_umi <- round(median(chondro$nCount_RNA))
counts <- LayerData(m01, layer = "counts")
if (any(counts@x != round(counts@x))) counts@x <- round(counts@x)
set.seed(params$seed)
ds <- CreateSeuratObject(SampleUMI(counts, max.umi = target_umi, upsample = FALSE))
ds <- NormalizeData(ds, normalization.method = pn$method, scale.factor = pn$scale_factor,
                    verbose = FALSE)
message(sprintf("patients down-sampled to <= %s UMIs (chondro median), median genes %s -> %s",
                fmt_n(target_umi), fmt_n(median(m01$nFeature_RNA)),
                fmt_n(median(ds$nFeature_RNA))))
q_ds <- map_one(chondro, ds, refdata = list(fate = "fate"))
rm(ds, counts, chondro); invisible(gc())

# --- 3. Patients onto the whole atlas (all three conditions) ------------------

atlas <- readRDS(file.path(paths$objects, "02_atlas", po$full_atlas_object))
atlas <- DietSeurat(atlas, layers = c("counts", "data"),
                    dimreducs = c("pca", "harmony", "umap_harmony"),
                    graphs = NULL)
fa <- fates[match(colnames(atlas), fates$barcode), ]
stopifnot(!anyNA(fa$barcode))
atlas$condition_fate <- paste(fa$condition, fa$fate, sep = ":")
atlas$fate_class <- fa$fate_class

old_umap <- Embeddings(atlas, "umap_harmony")
atlas <- RunUMAP(atlas, reduction = red, dims = seq_len(pn$n_pcs),
                 n.neighbors = params$umap$n_neighbors, min.dist = params$umap$min_dist,
                 reduction.name = "umap_harmony", seed.use = params$seed,
                 return.model = TRUE, verbose = FALSE)
new_umap <- Embeddings(atlas, "umap_harmony")
umap_check <- data.frame(cor_axis1 = cor(old_umap[, 1], new_umap[, 1]),
                         cor_axis2 = cor(old_umap[, 2], new_umap[, 2]),
                         max_abs_diff = max(abs(old_umap - new_umap)))
message(sprintf("full-atlas UMAP rebuilt: axis cor %.3f / %.3f, max diff %.2g",
                umap_check$cor_axis1, umap_check$cor_axis2, umap_check$max_abs_diff))

# position on the Fig 1 UMAP from all atlas cells; labels and score from fate cells
anchors_pos <- FindTransferAnchors(reference = atlas, query = m01,
                                   normalization.method = "LogNormalize",
                                   features = VariableFeatures(atlas),
                                   reference.reduction = red, dims = dims, verbose = FALSE)
q_pos <- MapQuery(anchorset = anchors_pos, query = m01, reference = atlas,
                  refdata = list(condition_fate = "condition_fate"),
                  reference.reduction = red, reduction.model = "umap_harmony",
                  transferdata.args = list(k.weight = pm$k_weight), verbose = FALSE)
u <- Embeddings(q_pos, "ref.umap")
rm(anchors_pos, q_pos); invisible(gc())
q_full <- map_one(atlas, m01, refdata = list(condition_fate = "condition_fate"))
rm(atlas); invisible(gc())

# --- 4. Per-cell flags and summaries -------------------------------------------

cells$mapping_score_ds <- q_ds$mapping_score[cells$barcode]
cells$fate_ds <- q_ds$predicted.fate[cells$barcode]
cells$full_condition_fate <- q_full$predicted.condition_fate[cells$barcode]
cells$full_score <- q_full$predicted.condition_fate.score[cells$barcode]
cells$mapping_score_full <- q_full$mapping_score[cells$barcode]
cells$full_umap_1 <- u[cells$barcode, 1]; cells$full_umap_2 <- u[cells$barcode, 2]
cells$off_atlas_chondro <- cells$mapping_score < thr
cells$off_atlas_ds <- cells$mapping_score_ds < thr
cells$off_atlas_full <- cells$mapping_score_full < thr    # descriptive: threshold from chondro
# primary definition: depth-controlled, not low-complexity, off at full depth AND at atlas depth
cells$off_atlas <- cells$depth_ok & cells$fate_class != "low_complexity" &
  cells$off_atlas_chondro & cells$off_atlas_ds

keep <- cells$depth_ok & cells$fate_class != "low_complexity"
pat_summ <- do.call(rbind, lapply(split(cells[keep, ], cells$sample[keep]), function(x) data.frame(
  unit = x$sample[1], kind = "patient", n_cells = nrow(x),
  median_mapping_score = median(x$mapping_score),
  frac_off_atlas = mean(x$off_atlas),
  frac_off_full_depth_only = mean(x$off_atlas_chondro),
  frac_off_downsampled_only = mean(x$off_atlas_ds),
  frac_off_whole_atlas = mean(x$off_atlas & x$off_atlas_full))))
don_summ <- data.frame(unit = loo_summ$donor, kind = "healthy_loo", n_cells = loo_summ$n_cells,
                       median_mapping_score = loo_summ$median_mapping_score,
                       frac_off_atlas = loo_summ$frac_off_atlas,
                       frac_off_full_depth_only = NA, frac_off_downsampled_only = NA,
                       frac_off_whole_atlas = NA)
summ <- rbind(don_summ, pat_summ)
print(summ, digits = 3)

# --- 5. Write ------------------------------------------------------------------

data.table::fwrite(loo, file.path(res_dir, "07_02_loo_calibration_cells.csv.gz"))
utils::write.csv(loo_summ, file.path(res_dir, "07_02_loo_calibration_summary.csv"), row.names = FALSE)
utils::write.csv(data.frame(quantile = po$calibration_quantile, threshold = thr,
                            n_calibration_cells = nrow(cal), target_umi = target_umi),
                 file.path(res_dir, "07_02_off_atlas_threshold.csv"), row.names = FALSE)
data.table::fwrite(cells, file.path(res_dir, "07_02_patient_off_atlas_cells.csv.gz"))
utils::write.csv(summ, file.path(res_dir, "07_02_off_atlas_summary.csv"), row.names = FALSE)
utils::write.csv(umap_check, file.path(res_dir, "07_02_full_atlas_umap_check.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
