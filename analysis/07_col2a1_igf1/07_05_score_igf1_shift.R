# =============================================================================
# 07_05_score_igf1_shift.R
# -----------------------------------------------------------------------------
# Purpose : Does IGF1 move patient cells against the patient-vs-healthy
#           direction? Evaluates the rescue gate fixed on 2026-09-24 before any
#           stage-07 result (params$col2a1_igf1$rescue_gate):
#             delta_disease = patient (untreated) - mean of the healthy donors
#             delta_igf1    = patient + IGF1 - patient (same library)
#             rescue        = -cos(delta_disease, delta_igf1)
#           for the global composition vector (log proportions over fates,
#           transferred labels for patients and healthy donors alike) and the
#           global expression vector (pseudobulk logCPM). Null: the largest
#           |cos| of delta_igf1 with the leave-one-out healthy deviations
#           (D_i - mean of the other three). Sensitivity: all cells vs
#           depth-controlled cells. Within-fate expression shifts are reported
#           descriptively. delta_disease contains the run effect (other
#           library); it dilutes -cos towards 0 and cannot create a rescue.
#           The shared untreated sample biases -cos upwards; a split-half
#           control (added after the gate result) quantifies this.
# Inputs  : <objects>/02_atlas/02_05_chondro_states.rds
#           <objects>/07_col2a1_igf1/07_01_col2a1_mapped.rds
#           <results>/07_col2a1_igf1/07_02_loo_calibration_cells.csv.gz
#           <results>/07_col2a1_igf1/07_02_patient_off_atlas_cells.csv.gz
#           <results>/02_atlas/02_07_fate_table.csv
# Outputs : <results>/07_col2a1_igf1/07_05_rescue_vectors.csv  (patient x vector x cell set)
#           <results>/07_col2a1_igf1/07_05_rescue_gate.csv     (criteria and verdict)
#           <results>/07_col2a1_igf1/07_05_rescue_within_fates.csv (descriptive)
#           <results>/07_col2a1_igf1/07_05_expression_genes.csv  (genes in the vectors)
#           <results>/07_col2a1_igf1/07_05_split_half_control.csv (shared-noise bias control)
# Feeds   : Fig S6C (gate not passed)
# Params  : params$col2a1_igf1 (rescue_gate, expression_min_cpm, composition_pseudocount)
# Runtime : ~5 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(edgeR)
})

STAGE  <- "07_col2a1_igf1"
SCRIPT <- "07_05_score_igf1_shift"
res_dir <- out_dir("results", STAGE)
pc <- params$col2a1_igf1; gate <- pc$rescue_gate

# --- 1. Load -----------------------------------------------------------------

loo <- data.table::fread(file.path(res_dir, "07_02_loo_calibration_cells.csv.gz"), data.table = FALSE)
pat <- data.table::fread(file.path(res_dir, "07_02_patient_off_atlas_cells.csv.gz"), data.table = FALSE)
ftab <- utils::read.csv(file.path(paths$results, "02_atlas", "02_07_fate_table.csv"))
fates <- sort(intersect(ftab$fate[ftab$class != "low_complexity"],
                        unique(c(loo$fate, loo$predicted_fate))))

ref <- readRDS(file.path(paths$objects, "02_atlas",
                         sprintf("02_05_%s_states.rds", pc$reference_condition)))
q <- readRDS(file.path(paths$objects, STAGE, "07_01_col2a1_mapped.rds"))
genes <- intersect(rownames(ref), rownames(q))
cnt_h <- LayerData(ref, assay = "RNA", layer = "counts")[genes, ]
cnt_p <- LayerData(q, assay = "RNA", layer = "counts")[genes, ]
rm(ref, q); invisible(gc())

patients <- sort(unique(pat$patient))
untreated <- setNames(sprintf("%s-chondro", patients), patients)
treated   <- setNames(sprintf("%s-chondro-IGF1", patients), patients)
donors <- sort(unique(loo$donor))

# --- 2. Vectors per unit ---------------------------------------------------------

unit_vectors <- function(cell_set) {
  h <- if (cell_set == "depth_ok") loo[loo$depth_ok, ] else loo
  p <- if (cell_set == "depth_ok") pat[pat$depth_ok, ] else pat
  unit_h <- setNames(h$donor, h$barcode); unit_p <- setNames(p$sample, p$barcode)

  comp <- cbind(
    sapply(donors, function(d) log_composition(h$predicted_fate[h$donor == d], fates,
                                               pc$composition_pseudocount)$log_prop),
    sapply(unname(c(untreated, treated)), function(s) log_composition(p$fate[p$sample == s], fates,
                                                              pc$composition_pseudocount)$log_prop))
  rownames(comp) <- fates

  sum_by <- function(cnt, unit) {
    units <- unique(unit)
    sapply(units, function(u) Matrix::rowSums(cnt[, names(unit)[unit == u], drop = FALSE]))
  }
  pb <- cbind(sum_by(cnt_h[, names(unit_h)], unit_h), sum_by(cnt_p[, names(unit_p)], unit_p))
  pb <- pb[, c(donors, untreated, treated)]
  y <- calcNormFactors(DGEList(pb))
  cp <- cpm(y)
  keep <- rowSums(cp >= pc$expression_min_cpm) == ncol(cp) &
    !rownames(cp) %in% genotype_genes(rownames(cp))
  expr <- cpm(y, log = TRUE, prior.count = 2)[keep, ]
  list(composition = comp, expression = expr)
}

rescue_rows <- function(mat, vector, cell_set) {
  healthy_mean <- rowMeans(mat[, donors])
  dev <- sapply(donors, function(d) mat[, d] - rowMeans(mat[, setdiff(donors, d), drop = FALSE]))
  do.call(rbind, lapply(patients, function(p) {
    d_dis  <- mat[, untreated[p]] - healthy_mean
    d_igf1 <- mat[, treated[p]] - mat[, untreated[p]]
    donor_cos <- apply(dev, 2, cosine, b = d_igf1)
    data.frame(patient = p, vector = vector, cell_set = cell_set, n_dims = nrow(mat),
               neg_cos = -cosine(d_dis, d_igf1),
               max_abs_donor_cos = max(abs(donor_cos)),
               magnitude_ratio = sqrt(sum(d_igf1^2)) / sqrt(sum(d_dis^2)),
               norm_disease = sqrt(sum(d_dis^2)), norm_igf1 = sqrt(sum(d_igf1^2)),
               t(setNames(donor_cos, paste0("cos_dev_", donors))))
  }))
}

vec <- list()
for (cs in c("depth_ok", "all_cells")) {
  v <- unit_vectors(cs)
  message(sprintf("%s: %d fates, %d genes", cs, nrow(v$composition), nrow(v$expression)))
  if (cs == "depth_ok") genes_used <- rownames(v$expression)
  vec[[cs]] <- rbind(rescue_rows(v$composition, "composition", cs),
                     rescue_rows(v$expression, "expression", cs))
}
vec <- do.call(rbind, vec)
print(vec[, 1:8], digits = 3)

# --- 3. Gate (pre-registered) ------------------------------------------------------

prim <- vec[vec$cell_set == "depth_ok", ]
sens <- vec[vec$cell_set == "all_cells", ]
key <- function(d) paste(d$patient, d$vector)
sens <- sens[match(key(prim), key(sens)), ]
crit <- data.frame(
  patient = prim$patient, vector = prim$vector, neg_cos = prim$neg_cos,
  c1_positive = prim$neg_cos > gate$min_neg_cos,
  c2_beyond_donor_null = prim$neg_cos > prim$max_abs_donor_cos,
  c3_sign_agrees_all_cells = sign(prim$neg_cos) == sign(sens$neg_cos))
crit$pass <- crit$c1_positive & crit$c2_beyond_donor_null &
  (!isTRUE(gate$require_depth_sign_agreement) | crit$c3_sign_agrees_all_cells)
verdict <- all(crit$pass)
crit <- rbind(crit, data.frame(patient = "all", vector = "all", neg_cos = NA,
                               c1_positive = all(crit$c1_positive),
                               c2_beyond_donor_null = all(crit$c2_beyond_donor_null),
                               c3_sign_agrees_all_cells = all(crit$c3_sign_agrees_all_cells),
                               pass = verdict))
print(crit, digits = 3)
message("RESCUE GATE: ", if (verdict) "PASSED -> main figure" else "NOT PASSED -> supplement")

# --- 4. Within fates (descriptive) ---------------------------------------------------
# healthy: own fate labels; patients: transferred labels; depth-controlled cells

h <- loo[loo$depth_ok & loo$fate_class != "low_complexity", ]
p <- pat[pat$depth_ok, ]
within <- do.call(rbind, lapply(fates, function(f) {
  hb <- h$barcode[h$fate == f]; hu <- h$donor[h$fate == f]
  ok_d <- names(which(table(hu) >= pc$min_cells_fate_unit))
  do.call(rbind, lapply(patients, function(pt) {
    b0 <- p$barcode[p$fate == f & p$sample == untreated[pt]]
    b1 <- p$barcode[p$fate == f & p$sample == treated[pt]]
    if (length(ok_d) < 2 || length(b0) < pc$min_cells_fate_unit ||
        length(b1) < pc$min_cells_fate_unit) return(NULL)
    pb <- cbind(sapply(ok_d, function(d) Matrix::rowSums(cnt_h[, hb[hu == d], drop = FALSE])),
                untreated = Matrix::rowSums(cnt_p[, b0, drop = FALSE]),
                treated = Matrix::rowSums(cnt_p[, b1, drop = FALSE]))
    y <- calcNormFactors(DGEList(pb))
    cp <- cpm(y)
    keep <- rowSums(cp >= pc$expression_min_cpm) == ncol(cp) &
      !rownames(cp) %in% genotype_genes(rownames(cp))
    e <- cpm(y, log = TRUE, prior.count = 2)[keep, ]
    d_dis <- e[, "untreated"] - rowMeans(e[, ok_d, drop = FALSE])
    d_igf1 <- e[, "treated"] - e[, "untreated"]
    data.frame(fate = f, patient = pt, n_healthy_donors = length(ok_d),
               n_untreated = length(b0), n_treated = length(b1), n_genes = sum(keep),
               neg_cos = -cosine(d_dis, d_igf1),
               magnitude_ratio = sqrt(sum(d_igf1^2)) / sqrt(sum(d_dis^2)))
  }))
}))
print(within, digits = 3)

# --- 4b. Split-half bias control (descriptive; does not change the gate) --------
# delta_disease and delta_igf1 share the untreated sample: its noise enters both
# with opposite sign and makes -cos positive without any effect. Here the
# untreated cells are split at random: half A gives delta_disease, half B the
# baseline of delta_igf1. Genes are fixed to those of the primary vector.

geno_all <- genotype_genes(genes)
rowsum_b <- function(cnt, b) Matrix::rowSums(cnt[, b, drop = FALSE])
logcpm_fixed <- function(pb, keep_genes = NULL) {
  y <- calcNormFactors(DGEList(pb))
  if (is.null(keep_genes)) {
    cp <- cpm(y)
    keep_genes <- rownames(cp)[rowSums(cp >= pc$expression_min_cpm) == ncol(cp) &
                                 !rownames(cp) %in% geno_all]
  }
  cpm(y, log = TRUE, prior.count = 2)[keep_genes, , drop = FALSE]
}
split_neg_cos <- function(h_pb, bA, bB, bT, keep_genes = NULL) {
  e <- logcpm_fixed(cbind(h_pb, A = rowsum_b(cnt_p, bA), B = rowsum_b(cnt_p, bB),
                          T = rowsum_b(cnt_p, bT)), keep_genes)
  hm <- rowMeans(e[, colnames(h_pb), drop = FALSE])
  -cosine(e[, "A"] - hm, e[, "T"] - e[, "B"])
}

hd <- loo[loo$depth_ok, ]; pd <- pat[pat$depth_ok, ]
h_pb_global <- sapply(donors, function(d) rowsum_b(cnt_h, hd$barcode[hd$donor == d]))
h_comp <- sapply(donors, function(d) log_composition(hd$predicted_fate[hd$donor == d], fates,
                                                     pc$composition_pseudocount)$log_prop)
split_rows <- list()
for (pt in patients) {
  b0 <- pd$barcode[pd$sample == untreated[pt]]; bT <- pd$barcode[pd$sample == treated[pt]]
  lab <- setNames(pd$fate, pd$barcode)
  for (r in seq_len(pc$split_half_n)) {
    set.seed(params$seed + r)
    bA <- sample(b0, floor(length(b0) / 2)); bB <- setdiff(b0, bA)
    lp <- function(b) log_composition(lab[b], fates, pc$composition_pseudocount)$log_prop
    split_rows[[length(split_rows) + 1]] <- data.frame(
      patient = pt, level = "global", fate = "all", rep = r,
      neg_cos_composition = -cosine(lp(bA) - rowMeans(h_comp), lp(bT) - lp(bB)),
      neg_cos_expression = split_neg_cos(h_pb_global, bA, bB, bT, genes_used))
    for (f in unique(within$fate[within$patient == pt])) {
      hf <- h[h$fate == f, ]
      ok_d <- names(which(table(hf$donor) >= pc$min_cells_fate_unit))
      h_pb <- sapply(ok_d, function(d) rowsum_b(cnt_h, hf$barcode[hf$donor == d]))
      fA <- bA[lab[bA] == f]; fB <- bB[lab[bB] == f]; fT <- bT[lab[bT] == f]
      if (min(length(fA), length(fB)) < pc$min_cells_fate_unit / 2) next
      split_rows[[length(split_rows) + 1]] <- data.frame(
        patient = pt, level = "within_fate", fate = f, rep = r,
        neg_cos_composition = NA, neg_cos_expression = split_neg_cos(h_pb, fA, fB, fT))
    }
  }
}
split_rows <- do.call(rbind, split_rows)
split_summ <- aggregate(cbind(neg_cos_expression) ~ patient + level + fate, split_rows,
                        function(x) c(median = median(x), min = min(x), max = max(x)))
split_summ <- do.call(data.frame, split_summ)
comp_summ <- aggregate(neg_cos_composition ~ patient, split_rows[split_rows$level == "global", ],
                       median)
names(comp_summ)[2] <- "median_neg_cos_composition_global"
split_summ <- merge(split_summ, comp_summ, by = "patient", all.x = TRUE)
print(split_summ, digits = 3)

# --- 5. Write ------------------------------------------------------------------

utils::write.csv(vec, file.path(res_dir, "07_05_rescue_vectors.csv"), row.names = FALSE)
utils::write.csv(crit, file.path(res_dir, "07_05_rescue_gate.csv"), row.names = FALSE)
utils::write.csv(within, file.path(res_dir, "07_05_rescue_within_fates.csv"), row.names = FALSE)
utils::write.csv(split_summ, file.path(res_dir, "07_05_split_half_control.csv"), row.names = FALSE)
utils::write.csv(data.frame(gene = genes_used), file.path(res_dir, "07_05_expression_genes.csv"),
                 row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
