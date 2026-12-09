# =============================================================================
# 03_04_compare_kidney_injury_states.R
# -----------------------------------------------------------------------------
# Purpose : Place undifferentiated UDCs relative to kidney injury states.
#           (1) Mouse ischaemia-reperfusion time course (Kirita et al. 2020):
#               Spearman correlation of UDC pseudobulks (per donor and per fate)
#               with pseudobulks per time point x cell-type group (tubule
#               segments, PEC, podocytes, urothelium, fibroblasts, endothelium;
#               1:1 orthologs, most variable shared genes). All groups are
#               included so that an injury response shared by all kidney cells
#               is not mistaken for a match to one cell type.
#           (2) Human AKI urine sediment (Klocke et al. 2022): score of each
#               urinary kidney-cell cluster's markers in UDC pseudobulks, against
#               random gene sets matched on mean expression in the KPMP kidney
#               reference (so the matching does not depend on UDCs).
#           (3) Positional HOX code per donor: renal HOX10-11 vs. posterior HOX13.
#           Depth-controlled fate cells; descriptive, no tests across donors.
# Inputs  : <results>/02_atlas/02_07_cell_fates.csv.gz, 02_01_embeddings.csv.gz
#           <objects>/02_atlas/02_05_undiff_states.rds             (counts)
#           <objects>/00_references/00_08_kirita_pseudobulk.tsv.gz
#           <objects>/00_references/00_04_kidney_singler.rds       (expression level for matching)
#           <external_references>/<params.kidney_injury.klocke.file>
# Outputs : <results>/03_undiff_identity/03_04_kirita_similarity.csv   (unit x time x cell group, rho, rank)
#           <results>/03_undiff_identity/03_04_kirita_peak.csv         (unit x cell group: time of highest rho)
#           <results>/03_undiff_identity/03_04_urine_aki_scores.csv    (unit x urine cluster, effect, z, p)
#           <results>/03_undiff_identity/03_04_urine_aki_markers.csv   (marker genes per urine cluster)
#           <results>/03_undiff_identity/03_04_hox_code.csv            (donor x HOX gene, logCPM)
# Feeds   : Fig 2 (HOX code, AKI urine scores)
# Params  : params$kidney_injury
# Runtime : ~3 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "03_undiff_identity"
SCRIPT <- "03_04_compare_kidney_injury_states"
res_dir <- out_dir("results", STAGE)
p <- params$kidney_injury
atl <- file.path(paths$results, "02_atlas")
rd <- function(f) data.table::fread(file.path(atl, f), data.table = FALSE)
logcpm <- function(m) log2(t(t(m) / colSums(m)) * 1e6 + 1)

# --- 1. UDC pseudobulks (undifferentiated, depth-controlled fate cells) ------------------

cells <- rd("02_07_cell_fates.csv.gz")
cells <- cells[cells$condition == "undiff", ]
emb <- rd("02_01_embeddings.csv.gz")
cells$nFeature_RNA <- emb$nFeature_RNA[match(cells$barcode, emb$barcode)]
cells <- cells[cells$nFeature_RNA / stats::median(cells$nFeature_RNA) >= p$depth_control_min_rel_genes &
               cells$fate_class != "low_complexity", ]

o <- readRDS(file.path(paths$objects, "02_atlas", "02_05_undiff_states.rds"))
cnt <- LayerData(o, layer = "counts")
cells <- cells[cells$barcode %in% colnames(cnt), ]
rm(o); invisible(gc())
pseudobulk <- function(group) {
  f <- factor(group)
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)))
  m <- as.matrix(cnt[, cells$barcode] %*% ind); colnames(m) <- levels(f); m
}
n_donor <- table(cells$donor); n_fate <- table(cells$fate)
pb <- cbind(pseudobulk(paste0("donor:", cells$donor)), pseudobulk(paste0("fate:", cells$fate)))
pb <- pb[, c(paste0("donor:", names(n_donor)[n_donor >= p$min_cells_unit]),
             paste0("fate:", names(n_fate)[n_fate >= p$min_cells_unit])), drop = FALSE]
L <- logcpm(pb)
donor_cols <- grep("^donor:", colnames(L), value = TRUE)
L <- cbind(L, "all:undiff" = rowMeans(L[, donor_cols]))                 # donors weighted equally
message(sprintf("  %d UDC pseudobulks (%d cells)", ncol(L), nrow(cells)))

unit_info <- function(u) data.frame(unit_type = sub(":.*", "", u), unit = sub("^[a-z]+:", "", u),
                                    n_cells = ifelse(startsWith(u, "donor:"), as.vector(n_donor[sub("^donor:", "", u)]),
                                              ifelse(startsWith(u, "fate:"), as.vector(n_fate[sub("^fate:", "", u)]),
                                                     nrow(cells))))

# --- 2. Mouse ischaemia-reperfusion time course (Kirita et al. 2020) ----------------------

k <- data.table::fread(file.path(paths$objects, "00_references", "00_08_kirita_pseudobulk.tsv.gz"),
                       data.table = FALSE)
km <- as.matrix(k[, -1]); rownames(km) <- k$gene
orth <- babelgene::orthologs(genes = rownames(km), species = "mouse", human = FALSE)
orth <- orth[!orth$symbol %in% orth$symbol[duplicated(orth$symbol)] &
             !orth$human_symbol %in% orth$human_symbol[duplicated(orth$human_symbol)], ]   # 1:1 only
km <- km[orth$symbol, , drop = FALSE]; rownames(km) <- orth$human_symbol
time <- sub("[|].*", "", colnames(km)); ctype <- sub(".*[|]", "", colnames(km))
grp <- stats::setNames(rep(names(p$kirita$groups), lengths(p$kirita$groups)), unlist(p$kirita$groups))
key <- ifelse(ctype %in% names(grp) & time %in% p$kirita$times, paste(time, grp[ctype], sep = "|"), NA)
K <- sapply(split(seq_along(key), key), function(i) rowSums(km[, i, drop = FALSE]))   # time x group sums
K <- K[, colSums(K) >= p$kirita$min_counts, drop = FALSE]
LK <- logcpm(K)
shared <- intersect(rownames(LK), rownames(L))
genes_k <- names(sort(apply(LK[shared, ], 1, stats::var), decreasing = TRUE))[seq_len(p$kirita$n_var_genes)]
message(sprintf("  Kirita: %d 1:1 orthologs, %d pseudobulks, %d shared variable genes",
                nrow(orth), ncol(K), length(genes_k)))

rho <- stats::cor(L[genes_k, ], LK[genes_k, ], method = "spearman")      # units x mouse states
kir <- do.call(rbind, lapply(rownames(rho), function(u) {
  r <- rho[u, ]
  data.frame(unit_info(u), mouse_state = names(r), time = sub("[|].*", "", names(r)),
             cell_group = sub(".*[|]", "", names(r)), rho = unname(r),
             rank = rank(-r, ties.method = "min"), n_states = length(r), row.names = NULL)
}))
# per unit and cell group: time point of highest similarity
peak <- stats::aggregate(rho ~ unit_type + unit + cell_group, kir, max)
peak$peak_time <- kir$time[match(paste(peak$unit_type, peak$unit, peak$cell_group, peak$rho),
                                 paste(kir$unit_type, kir$unit, kir$cell_group, kir$rho))]

# --- 3. Human AKI urine sediment (Klocke et al. 2022) ---------------------------------------

kl <- readRDS(file.path(paths$external_references, p$klocke$file))
kl <- as.data.frame(kl)
kl <- kl[kl$p_val_adj < p$klocke$max_padj & kl$avg_log2FC > p$klocke$min_log2fc & kl$pct.1 >= p$klocke$min_pct_in, ]
kl <- kl[order(kl$cluster, -kl$avg_log2FC), ]
mk <- do.call(rbind, lapply(split(kl, as.character(kl$cluster)), function(z) utils::head(z, p$klocke$n_markers)))
mk <- mk[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")]

kf <- readRDS(file.path(paths$objects, "00_references", "00_04_kidney_singler.rds"))
lab <- factor(SummarizedExperiment::colData(kf)$label.fine)
xk <- SingleCellExperiment::logcounts(kf)
ind <- Matrix::sparseMatrix(i = seq_along(lab), j = as.integer(lab), x = 1, dims = c(length(lab), nlevels(lab)))
level <- rowMeans(as.matrix(xk %*% ind) %*% diag(1 / tabulate(as.integer(lab))))   # mean over kidney cell types
rm(kf, xk); invisible(gc())

common <- intersect(rownames(L), names(level))
bins <- stats::setNames(dplyr::ntile(rank(level[common], ties.method = "first"), p$matched_null$n_bins), common)
set.seed(params$seed)
null_sets <- lapply(split(mk$gene, mk$cluster), function(g) {       # one matched null per cluster, shared by units
  g <- intersect(g, common); if (length(g) < 5) return(NULL)
  need <- table(bins[g]); pool <- split(common, bins[common])
  list(genes = g, draws = replicate(p$matched_null$n_perm, unlist(lapply(names(need), function(b)
    sample(pool[[b]], need[[b]], replace = TRUE))), simplify = FALSE))
})
null_sets <- null_sets[!vapply(null_sets, is.null, logical(1))]
uri <- do.call(rbind, lapply(colnames(L), function(u) {
  x <- L[common, u]
  do.call(rbind, lapply(names(null_sets), function(cl) {
    ns <- null_sets[[cl]]; obs <- mean(x[ns$genes]); nul <- vapply(ns$draws, function(d) mean(x[d]), 1)
    data.frame(unit_info(u), cluster = cl, n_markers = length(ns$genes), effect = obs - mean(nul),
               z = (obs - mean(nul)) / stats::sd(nul),
               p_perm = (sum(abs(nul - mean(nul)) >= abs(obs - mean(nul))) + 1) / (length(nul) + 1),
               row.names = NULL)
  }))
}))

# --- 4. HOX code per donor --------------------------------------------------------------------

hox_genes <- c(p$hox_renal, p$hox_distal)
hox <- do.call(rbind, lapply(donor_cols, function(u) data.frame(
  donor = sub("^donor:", "", u), gene = hox_genes,
  set = ifelse(hox_genes %in% p$hox_renal, "renal", "distal"),
  logcpm = ifelse(hox_genes %in% rownames(L), L[match(hox_genes, rownames(L)), u], NA), row.names = NULL)))

# --- 5. Write ----------------------------------------------------------------------------------

utils::write.csv(kir, file.path(res_dir, "03_04_kirita_similarity.csv"), row.names = FALSE)
utils::write.csv(peak, file.path(res_dir, "03_04_kirita_peak.csv"), row.names = FALSE)
utils::write.csv(uri, file.path(res_dir, "03_04_urine_aki_scores.csv"), row.names = FALSE)
utils::write.csv(mk, file.path(res_dir, "03_04_urine_aki_markers.csv"), row.names = FALSE)
utils::write.csv(hox, file.path(res_dir, "03_04_hox_code.csv"), row.names = FALSE)

top <- kir[kir$unit_type == "all", ]; top <- top[order(-top$rho), ]
message("  closest mouse states (all undiff): ", paste(utils::head(top$mouse_state, 5), collapse = ", "))
tu <- uri[uri$unit_type == "all", ]; tu <- tu[order(-tu$effect), ]
message("  strongest urine clusters: ", paste(utils::head(tu$cluster, 5), collapse = ", "))
sessionInfo_to_log(STAGE, SCRIPT)
