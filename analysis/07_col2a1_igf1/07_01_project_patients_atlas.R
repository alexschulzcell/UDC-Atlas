# =============================================================================
# 07_01_project_patients_atlas.R
# -----------------------------------------------------------------------------
# Purpose : Project the COL2A1 patient cells (P1, P2 +/- IGF1; one library)
#           onto the atlas chondro fate catalogue, without integrating them
#. Anchors are found in the space of the chondro UMAP
#           (harmony, which keeps the PCA loadings); every patient cell gets a
#           transferred fate and state, prediction scores, a mapping score
#           ("is there anything like this cell in the atlas?"), a position on
#           the chondro UMAP and a depth flag (relative to its own
#           library). The UMAP position comes from the full catalogue; labels
#           and mapping scores come from the fate cells only (the low-complexity
#           class is not a fate, and its RNA-poor cells sit in the centre
#           of the PCA and attract every poorly matched cell). The label
#           transfer is repeated in the uncorrected PCA as a sensitivity check.
# Inputs  : <objects>/02_atlas/02_05_chondro_states.rds
#           <results>/02_atlas/02_07_cell_fates.csv.gz
#           <objects>/01_qc/01_06_col2a1_clean.rds
# Outputs : <objects>/07_col2a1_igf1/07_01_col2a1_mapped.rds
#           <results>/07_col2a1_igf1/07_01_patient_cell_fates.csv.gz
#           <results>/07_col2a1_igf1/07_01_reference_umap.csv.gz
#           <results>/07_col2a1_igf1/07_01_mapping_summary.csv   (per sample)
#           <results>/07_col2a1_igf1/07_01_umap_model_check.csv
# Feeds   : Fig 4a, Fig S4a; input of 07_02, 07_04
# Params  : params$col2a1_igf1, params$annotation$mapping, params$umap
# Runtime : ~10 min, ~6 GB RAM
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "07_col2a1_igf1"
SCRIPT <- "07_01_project_patients_atlas"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
pc <- params$col2a1_igf1; pm <- params$annotation$mapping
dims <- seq_len(pm$dims)
options(future.globals.maxSize = Inf)   # see 02_03

# --- 1. Load -----------------------------------------------------------------

ref <- readRDS(file.path(paths$objects, "02_atlas",
                         sprintf("02_05_%s_states.rds", pc$reference_condition)))
fates <- data.table::fread(file.path(paths$results, "02_atlas", "02_07_cell_fates.csv.gz"),
                           data.table = FALSE)
fates <- fates[match(colnames(ref), fates$barcode), ]
if (anyNA(fates$barcode)) stop("reference cells without a fate in 02_07")
ref$fate <- fates$fate; ref$state <- fates$state; ref$fate_class <- fates$fate_class

q <- readRDS(file.path(paths$objects, "01_qc", "01_06_col2a1_clean.rds"))
q <- NormalizeData(q, normalization.method = params$normalisation$method,
                   scale.factor = params$normalisation$scale_factor, verbose = FALSE)
message(sprintf("reference %s cells, query %s cells", fmt_n(ncol(ref)), fmt_n(ncol(q))))

# --- 2. UMAP model on the reference ------------------------------------------
# 02_05 did not keep the uwot model. Rebuild it with the same reduction,
# parameters and seed, and check that the layout is the Fig 3 layout.

old_umap <- Embeddings(ref, "umap")
ref <- RunUMAP(ref, reduction = pc$reference_reduction, dims = dims,
               n.neighbors = params$umap$n_neighbors, min.dist = params$umap$min_dist,
               seed.use = params$seed, return.model = TRUE, verbose = FALSE)
new_umap <- Embeddings(ref, "umap")
umap_check <- data.frame(
  cor_axis1 = cor(old_umap[, 1], new_umap[, 1]), cor_axis2 = cor(old_umap[, 2], new_umap[, 2]),
  max_abs_diff = max(abs(old_umap - new_umap)),
  # rank agreement of distances to 500 random anchor cells (layout-level check)
  cor_dist = {
    set.seed(params$seed); i <- sample(nrow(old_umap), 500)
    cor(as.vector(dist(old_umap[i, ])), as.vector(dist(new_umap[i, ])), method = "spearman")
  })
message(sprintf("UMAP rebuilt: axis cor %.3f / %.3f, distance rho %.3f, max diff %.2g",
                umap_check$cor_axis1, umap_check$cor_axis2, umap_check$cor_dist,
                umap_check$max_abs_diff))

# --- 3. Anchors, label transfer and projection --------------------------------

# UMAP position: full catalogue (the Fig 3 layout)
anchors_full <- FindTransferAnchors(reference = ref, query = q,
                                    normalization.method = "LogNormalize",
                                    features = VariableFeatures(ref),
                                    reference.reduction = pc$reference_reduction, dims = dims,
                                    verbose = FALSE)
q <- MapQuery(anchorset = anchors_full, query = q, reference = ref,
              refdata = list(fate_fullref = "fate"),
              reference.reduction = pc$reference_reduction, reduction.model = "umap",
              transferdata.args = list(k.weight = pm$k_weight), verbose = FALSE)
rm(anchors_full); invisible(gc())

# Labels and mapping score: fate cells only (reductions and HVGs kept)
ref_f <- subset(ref, subset = fate_class != "low_complexity")
VariableFeatures(ref_f) <- VariableFeatures(ref)
message(sprintf("fate reference: %s of %s cells", fmt_n(ncol(ref_f)), fmt_n(ncol(ref))))

transfer <- function(reduction) {
  anchors <- FindTransferAnchors(reference = ref_f, query = q,
                                 normalization.method = "LogNormalize",
                                 features = VariableFeatures(ref_f),
                                 reference.reduction = reduction, dims = dims, verbose = FALSE)
  m <- TransferData(anchorset = anchors, refdata = list(fate = "fate", state = "state"),
                    reference = ref_f, query = q, k.weight = pm$k_weight, verbose = FALSE)
  list(anchors = anchors, q = m)
}

message("== label transfer in ", pc$reference_reduction)
main <- transfer(pc$reference_reduction)
ms <- tryCatch(MappingScore(anchors = main$anchors, ndim = pm$dims),
               error = function(e) { message("   MappingScore failed: ", conditionMessage(e)); NULL })

message("== sensitivity: label transfer in ", pc$sensitivity_reduction)
sens <- transfer(pc$sensitivity_reduction)

# --- 4. Per-cell table ---------------------------------------------------------

m <- main$q
md <- m[[]]
lib_median <- median(md$nFeature_RNA)            # one library: P1/P2 +/- IGF1
u <- Embeddings(q, "ref.umap")[colnames(m), ]
cells <- data.frame(
  barcode = colnames(m), sample = md$sample_id, patient = md$donor,
  treatment = md$treatment, nFeature_RNA = md$nFeature_RNA, nCount_RNA = md$nCount_RNA,
  rel_genes = md$nFeature_RNA / lib_median,
  depth_ok = md$nFeature_RNA / lib_median >= pc$depth_control_min_rel_genes,
  fate = md$predicted.fate, fate_score = md$predicted.fate.score,
  state = md$predicted.state, state_score = md$predicted.state.score,
  fate_sensitivity = sens$q$predicted.fate[colnames(m)],
  fate_fullref = q$predicted.fate_fullref[colnames(m)],
  mapping_score = if (is.null(ms)) NA_real_ else ms[colnames(m)],
  ref_umap_1 = u[, 1], ref_umap_2 = u[, 2])
fate_class <- setNames(fates$fate_class, fates$fate)[!duplicated(fates$fate)]
cells$fate_class <- unname(fate_class[cells$fate])
cells$mapping_ok <- cells$mapping_score >= pc$mapping_score_ok

ps <- t(as.matrix(LayerData(m[["prediction.score.fate"]], layer = "data")))
colnames(ps) <- paste0("pred_", colnames(ps))
cells <- cbind(cells, ps[cells$barcode, , drop = FALSE])

summ <- do.call(rbind, lapply(split(cells, cells$sample), function(d) data.frame(
  sample = d$sample[1], patient = d$patient[1], treatment = d$treatment[1],
  n_cells = nrow(d), median_genes = median(d$nFeature_RNA),
  frac_depth_ok = mean(d$depth_ok),
  median_mapping_score = median(d$mapping_score),
  frac_mapping_below_ok = mean(!d$mapping_ok),
  median_fate_score = median(d$fate_score),
  frac_low_complexity_fullref = mean(d$fate_fullref == "low_complexity"),
  agreement_sensitivity = mean(d$fate == d$fate_sensitivity))))
print(summ, digits = 3)

# --- 5. Write ------------------------------------------------------------------

ru <- Embeddings(ref, "umap")
ref_tab <- data.frame(barcode = colnames(ref), donor = ref$donor, fate = ref$fate,
                      fate_class = ref$fate_class, state = ref$state,
                      umap_1 = ru[, 1], umap_2 = ru[, 2])

m <- DietSeurat(m, layers = c("counts", "data"),
                dimreducs = grep("^ref\\.", Reductions(m), value = TRUE))
saveRDS(m, file.path(obj_dir, "07_01_col2a1_mapped.rds"))
data.table::fwrite(cells, file.path(res_dir, "07_01_patient_cell_fates.csv.gz"))
data.table::fwrite(ref_tab, file.path(res_dir, "07_01_reference_umap.csv.gz"))
utils::write.csv(summ, file.path(res_dir, "07_01_mapping_summary.csv"), row.names = FALSE)
utils::write.csv(umap_check, file.path(res_dir, "07_01_umap_model_check.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
