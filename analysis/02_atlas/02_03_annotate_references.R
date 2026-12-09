# =============================================================================
# 02_03_annotate_references.R
# -----------------------------------------------------------------------------
# Purpose : Annotate every atlas cell against every reference with two
#           independent methods:
#             (1) SingleR (correlation; per cell and per cluster), and
#             (2) Seurat reference mapping (anchor transfer + projection onto
#                 the reference UMAP, with prediction and mapping scores).
#           All conditions are mapped to all references; cross-condition
#           mapping is the baseline against which lineage fidelity is judged.
#           Scores are reported, never used to exclude cells.
# Inputs  : <objects>/02_atlas/02_02_atlas_clustered.rds
#           <objects>/00_references/00_0*_{singler,mapref}.rds (stage 00; params$annotation)
# Outputs : <results>/02_atlas/02_03_singler_<ref>_cells.csv.gz   (label, pruned, delta)
#           <results>/02_atlas/02_03_singler_<ref>_scores.csv.gz  (per-label scores)
#           <results>/02_atlas/02_03_singler_clusters.csv         (cluster-level labels)
#           <results>/02_atlas/02_03_mapping_<ref>_cells.csv.gz   (label, scores, ref UMAP)
#           <results>/02_atlas/02_03_label_composition.csv        (per sample x ref x label)
#           <results>/02_atlas/02_03_cluster_label_summary.csv    (majority labels per cluster)
# Feeds   : Fig 2 (kidney and urothelium mapping, via 03_01), stages 03-04
# Params  : params$annotation
# Usage   : Rscript 02_03_annotate_references.R [--mapping-only] [ref ...]
#           Without references all are run; with references only the named
#           ones (their per-reference files are rewritten). --mapping-only skips
#           SingleR. The summaries are always rebuilt from every per-reference
#           file on disk.
# Runtime : ~45-60 min for all references, ~10 GB RAM
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SingleR)
  library(SummarizedExperiment)
})

STAGE  <- "02_atlas"
SCRIPT <- "02_03_annotate_references"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
pa <- params$annotation

ref_path <- function(f) {
  if (startsWith(f, "objects:")) file.path(paths$objects, sub("^objects:", "", f))
  else file.path(paths$references, "atlases", f)
}

# Seurat's anchor functions run through future; with the sequential plan
# nothing is copied, but future still checks the size of the captured closure
# (~12 GiB for 40k cells) against its 500 MB default. Lift the check.
options(future.globals.maxSize = Inf)

cli <- commandArgs(trailingOnly = TRUE)
mapping_only <- "--mapping-only" %in% cli
run_refs <- setdiff(cli, "--mapping-only")
if (!length(run_refs)) run_refs <- names(pa$references)
stopifnot(all(run_refs %in% names(pa$references)))
message("References to run: ", paste(run_refs, collapse = ", "))

atlas <- readRDS(file.path(obj_dir, "02_02_atlas_clustered.rds"))
atlas <- DietSeurat(atlas, layers = c("counts", "data"), dimreducs = NULL, graphs = NULL)
logc  <- LayerData(atlas, layer = "data")
md    <- atlas[[]]

write_gz <- function(df, name) data.table::fwrite(df, file.path(res_dir, name))

# --- 1. SingleR ---------------------------------------------------------------

for (r in if (mapping_only) character(0) else run_refs) {
  cfg <- pa$references[[r]]
  ref <- readRDS(ref_path(cfg$file))
  labels <- ref[[cfg$label]]
  is_sc <- ncol(ref) > 2000                    # HPCA is bulk: classic markers
  message(sprintf("== SingleR %-18s %d labels, %s ref samples", r,
                  length(unique(labels)), fmt_n(ncol(ref))))
  args <- list(test = logc, ref = ref, labels = labels, assay.type.ref = "logcounts")
  if (is_sc) args <- c(args, de.method = pa$singler$de_method_sc, aggr.ref = pa$singler$aggr_ref)

  set.seed(params$seed)
  pc <- do.call(SingleR, args)
  write_gz(data.frame(barcode = rownames(pc), label = pc$labels, pruned = pc$pruned.labels,
                      delta_next = pc$delta.next),
           sprintf("02_03_singler_%s_cells.csv.gz", r))
  write_gz(data.frame(barcode = rownames(pc), pc$scores, check.names = FALSE),
           sprintf("02_03_singler_%s_scores.csv.gz", r))

  pcl <- do.call(SingleR, c(args, list(clusters = md$cluster)))
  write_gz(data.frame(cluster = rownames(pcl), reference = r,
                      label = pcl$labels, pruned = pcl$pruned.labels),
           sprintf("02_03_singler_%s_clusters.csv.gz", r))
  rm(ref, pc, pcl); invisible(gc())
}

# --- 2. Seurat reference mapping ----------------------------------------------

for (r in run_refs) {
  cfg <- pa$references[[r]]
  if (is.null(cfg$mapref)) next
  ref <- readRDS(ref_path(cfg$mapref))
  message(sprintf("== Mapping %-18s %s ref cells", r, fmt_n(ncol(ref))))

  anchors <- FindTransferAnchors(reference = ref, query = atlas,
                                 normalization.method = "LogNormalize",
                                 reference.reduction = "pca",
                                 dims = seq_len(pa$mapping$dims), verbose = FALSE)
  q <- MapQuery(anchorset = anchors, query = atlas, reference = ref,
                refdata = list(label = cfg$mapref_label),
                reference.reduction = "pca", reduction.model = "umap",
                transferdata.args = list(k.weight = pa$mapping$k_weight),
                verbose = FALSE)

  out <- data.frame(barcode = colnames(q), label = q$predicted.label,
                    score = q$predicted.label.score)
  if (isTRUE(pa$mapping$mapping_score)) {
    ms <- tryCatch(MappingScore(anchors = anchors, ndim = pa$mapping$dims),
                   error = function(e) { message("   MappingScore failed: ", conditionMessage(e)); NULL })
    out$mapping_score <- if (is.null(ms)) NA_real_ else ms[colnames(q)]
  }
  u <- Embeddings(q, "ref.umap")
  out$ref_umap_1 <- u[, 1]; out$ref_umap_2 <- u[, 2]
  ps <- t(as.matrix(LayerData(q[["prediction.score.label"]], layer = "data")))
  colnames(ps) <- paste0("pred_", colnames(ps))
  out <- cbind(out, ps[colnames(q), , drop = FALSE])
  write_gz(out, sprintf("02_03_mapping_%s_cells.csv.gz", r))

  # reference UMAP of the reference itself, for plotting our cells on top
  ru <- Embeddings(ref, "umap")
  write_gz(data.frame(cell = rownames(ru), umap_1 = ru[, 1], umap_2 = ru[, 2],
                      label = ref[[cfg$mapref_label]][, 1]),
           sprintf("02_03_reference_umap_%s.csv.gz", r))

  rm(ref, anchors, q, out, ps); invisible(gc())
}

# --- 3. Summaries (from every per-reference file on disk) --------------------

read_gz <- function(name) data.table::fread(file.path(res_dir, name), data.table = FALSE)
for (r in names(pa$references)) {
  f_s <- sprintf("02_03_singler_%s_cells.csv.gz", r)
  f_m <- sprintf("02_03_mapping_%s_cells.csv.gz", r)
  if (file.exists(file.path(res_dir, f_s))) {
    s <- read_gz(f_s); md[[paste0("singler_", r)]] <- s$pruned[match(rownames(md), s$barcode)]
  }
  if (file.exists(file.path(res_dir, f_m))) {
    m <- read_gz(f_m)
    md[[paste0("mapping_", r)]] <- m$label[match(rownames(md), m$barcode)]
    md[[paste0("mapping_", r, "_score")]] <- m$score[match(rownames(md), m$barcode)]
  }
}
cl_files <- list.files(res_dir, pattern = "^02_03_singler_.*_clusters\\.csv\\.gz$", full.names = TRUE)
utils::write.csv(do.call(rbind, lapply(cl_files, data.table::fread, data.table = FALSE)),
                 file.path(res_dir, "02_03_singler_clusters.csv"), row.names = FALSE)

lab_cols <- grep("^(singler|mapping)_[a-z0-9_]+$", colnames(md), value = TRUE)
lab_cols <- lab_cols[!grepl("_score$", lab_cols)]

comp <- do.call(rbind, lapply(lab_cols, function(k) {
  tab <- as.data.frame(table(sample_id = md$sample_id, label = md[[k]], useNA = "ifany"))
  tab$method <- sub("_.*$", "", k); tab$reference <- sub("^(singler|mapping)_", "", k)
  tab$frac <- tab$Freq / ave(tab$Freq, tab$sample_id, FUN = sum)
  tab
}))
utils::write.csv(comp, file.path(res_dir, "02_03_label_composition.csv"), row.names = FALSE)

clsum <- do.call(rbind, lapply(split(md, md$cluster), function(d) {
  row <- data.frame(cluster = d$cluster[1], n_cells = nrow(d))
  for (k in lab_cols) {
    t <- sort(table(d[[k]], useNA = "no"), decreasing = TRUE)
    row[[k]] <- if (length(t)) names(t)[1] else NA
    row[[paste0(k, "_frac")]] <- if (length(t)) as.numeric(t[1]) / nrow(d) else NA
  }
  row
}))
utils::write.csv(clsum, file.path(res_dir, "02_03_cluster_label_summary.csv"), row.names = FALSE)

saveRDS(md, file.path(obj_dir, "02_03_cell_annotations.rds"))
sessionInfo_to_log(STAGE, SCRIPT)
