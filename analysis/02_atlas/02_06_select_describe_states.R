# =============================================================================
# 02_06_select_describe_states.R
# -----------------------------------------------------------------------------
# Purpose : (1) Choose the resolution per condition from the 02_05 stability
#           sweep: the highest resolution at which >= min_frac_cells_stable of
#           the cells lie in reproducible states; states < min_cells_state are
#           flagged "minor" and do not block. (2) Build the fate catalogue: one
#           profile per state with size,
#           donor composition, QC, cell cycle, markers (within its condition),
#           module scores (relative to its condition), and the reference labels
#           it maps to. This is the evidence the state names are chosen from;
#           it computes descriptions only, no tests.
# Inputs  : <results>/02_atlas/02_05_stability_sweep.csv
#           <results>/02_atlas/02_05_cell_clusters_sweep.csv.gz
#           <objects>/02_atlas/02_05_<condition>_states.rds
#           <results>/02_atlas/02_01_embeddings.csv.gz
#           <results>/02_atlas/02_03_mapping_<ref>_cells.csv.gz
#           <results>/02_atlas/02_04_module_scores_cells.csv.gz
#           <results>/01_qc/01_04_cell_intronic_fraction.csv.gz
# Outputs : <results>/02_atlas/02_06_chosen_resolution.csv
#           <results>/02_atlas/02_06_cell_states.csv.gz      (chosen state per cell)
#           <results>/02_atlas/02_06_state_catalog.csv
#           <results>/02_atlas/02_06_state_markers.csv.gz
#           <results>/02_atlas/02_06_state_modules.csv
#           <results>/02_atlas/02_06_state_reference_labels.csv
#           <results>/02_atlas/02_06_state_composition.csv   (donor x state shares)
# Feeds   : cell-state naming (config/state_names.yaml), Fig 3b, Fig 4
# Params  : params$states, params$annotation
# Runtime : ~5 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(presto)
})

STAGE  <- "02_atlas"
SCRIPT <- "02_06_select_describe_states"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
ps <- params$states
rd <- function(f) data.table::fread(file.path(res_dir, f), data.table = FALSE)

# --- 0. Choose the resolution per condition -------------------------------

sweep <- utils::read.csv(file.path(res_dir, "02_05_stability_sweep.csv"))
sweep_cells <- rd("02_05_cell_clusters_sweep.csv.gz")
choice <- do.call(rbind, lapply(split(sweep, sweep$condition), function(d) {
  per_res <- do.call(rbind, lapply(split(d, d$resolution), function(x) {
    big <- x$n_cells >= ps$min_cells_state
    data.frame(resolution = x$resolution[1], n_states = sum(big), n_minor = sum(!big),
               frac_cells_stable = sum(x$n_cells[big & x$stability >= ps$min_stability]) /
                                   sum(x$n_cells[big]))
  }))
  ok <- per_res$frac_cells_stable >= ps$min_frac_cells_stable
  best <- if (any(ok)) max(per_res$resolution[ok]) else min(per_res$resolution)
  cbind(condition = d$condition[1], per_res, chosen = per_res$resolution == best)
}))
chosen <- choice[choice$chosen, ]
print(chosen, row.names = FALSE)

cells <- do.call(rbind, lapply(seq_len(nrow(chosen)), function(i) {
  cond <- chosen$condition[i]; col <- paste0("state_res_", chosen$resolution[i])
  x <- sweep_cells[sweep_cells$condition == cond, ]
  data.frame(barcode = x$barcode, condition = cond, state = paste0(cond, "_", x[[col]]),
             umap_cond_1 = x$umap_cond_1, umap_cond_2 = x$umap_cond_2)
}))
n_state <- table(cells$state)
cells$minor <- cells$state %in% names(n_state)[n_state < ps$min_cells_state]
stab_chosen <- merge(sweep, chosen[, c("condition", "resolution")], by = c("condition", "resolution"))
stab_chosen$state <- paste0(stab_chosen$condition, "_", stab_chosen$state)
emb   <- rd("02_01_embeddings.csv.gz")
intr  <- data.table::fread(file.path(paths$results, "01_qc", "01_04_cell_intronic_fraction.csv.gz"),
                           data.table = FALSE)
mods  <- rd("02_04_module_scores_cells.csv.gz")

md <- merge(cells, emb[, c("barcode", "donor", "nFeature_RNA", "percent_mt", "Phase")], by = "barcode")
md$intronic <- intr$intronic_fraction[match(md$barcode, intr$barcode)]
md$rel_genes <- md$nFeature_RNA / ave(md$nFeature_RNA, md$condition, FUN = stats::median)

# --- 1. Markers within each condition ----------------------------------------

markers <- do.call(rbind, lapply(names(PAL_CONDITION), function(cond) {
  o <- readRDS(file.path(obj_dir, sprintf("02_05_%s_states.rds", cond)))
  o$state <- cells$state[match(colnames(o), cells$barcode)]
  m <- presto::wilcoxauc(LayerData(o, layer = "data"), o$state)
  m <- m[m$logFC > 0 & m$auc >= 0.6, ]
  m$condition <- cond
  m[order(m$group, -m$auc), ]
}))
names(markers)[names(markers) == "group"] <- "state"
markers$specific <- markers$auc >= params$clustering$markers$min_auc &
                    markers$logFC >= params$clustering$markers$min_logfc &
                    markers$pct_in >= params$clustering$markers$min_pct_in

# --- 2. Modules relative to the condition --------------------------------------

sig <- setdiff(colnames(mods), "barcode")
mm <- merge(md[, c("barcode", "condition", "state")], mods, by = "barcode")
mod_tab <- do.call(rbind, lapply(split(mm, mm$condition), function(d) {
  mu <- colMeans(d[, sig]); sdv <- apply(d[, sig], 2, stats::sd)
  do.call(rbind, lapply(split(d, d$state), function(s) {
    m <- colMeans(s[, sig])
    data.frame(condition = s$condition[1], state = s$state[1], signature = sig,
               mean = m, z_vs_condition = (m - mu) / sdv)
  }))
}))

# --- 3. Reference labels --------------------------------------------------------

refs <- names(Filter(function(x) !is.null(x$mapref), params$annotation$references))
ref_tab <- do.call(rbind, lapply(refs, function(r) {
  m <- rd(sprintf("02_03_mapping_%s_cells.csv.gz", r))
  m <- merge(md[, c("barcode", "condition", "state")], m[, c("barcode", "label", "score")],
             by = "barcode")
  t <- as.data.frame(table(state = m$state, label = m$label))
  t <- t[t$Freq > 0, ]
  t$frac <- t$Freq / ave(t$Freq, t$state, FUN = sum)
  t$mean_score <- mapply(function(s, l) mean(m$score[m$state == s & m$label == l]),
                         as.character(t$state), as.character(t$label))
  t$reference <- r
  t
}))

# --- 4. Composition: share of each donor's cells in each state -----------------

# the full table includes empty state x foreign-condition combinations; keep
# each state only within its own condition (zero counts for a donor stay)
comp <- as.data.frame(table(condition = md$condition, donor = md$donor, state = md$state))
comp <- comp[startsWith(as.character(comp$state), paste0(as.character(comp$condition), "_")), ]
comp$frac_of_donor <- comp$Freq / ave(comp$Freq, comp$condition, comp$donor, FUN = sum)

# --- 5. Catalogue --------------------------------------------------------------

top_lab <- function(r, s) {
  x <- ref_tab[ref_tab$reference == r & ref_tab$state == s, ]
  if (!nrow(x)) return(c(NA, NA))
  x <- x[order(-x$frac), ][1, ]
  c(as.character(x$label), round(x$frac, 2))
}

catalog <- do.call(rbind, lapply(split(md, md$state), function(d) {
  s <- d$state[1]; cond <- d$condition[1]
  totals <- table(md$donor[md$condition == cond])
  mk <- markers[markers$state == s & markers$specific, ]
  mo <- mod_tab[mod_tab$state == s, ]
  mo <- mo[order(-mo$z_vs_condition), ]
  row <- data.frame(
    condition = cond, state = s, n_cells = nrow(d), minor = d$minor[1],
    stability = stab_chosen$stability[match(s, stab_chosen$state)],
    frac_of_condition = nrow(d) / sum(md$condition == cond),
    donor_entropy = donor_entropy(d$donor, totals),
    median_rel_genes = stats::median(d$rel_genes), median_pct_mt = stats::median(d$percent_mt),
    median_intronic = stats::median(d$intronic), frac_cycling = mean(d$Phase != "G1"),
    n_specific_markers = nrow(mk),
    top_markers = paste(head(mk$feature, ps$top_markers), collapse = ", "),
    top_modules = paste(sprintf("%s (%+.1f)", head(mo$signature, 4), head(mo$z_vs_condition, 4)),
                        collapse = "; "))
  for (x in sort(unique(md$donor))) row[[paste0("frac_", x)]] <- mean(d$donor == x)
  for (r in refs) {
    tl <- top_lab(r, s)
    row[[paste0(r, "_label")]] <- tl[1]; row[[paste0(r, "_frac")]] <- as.numeric(tl[2])
  }
  row
}))
catalog <- catalog[order(catalog$condition, -catalog$n_cells), ]

# --- 6. Write ----------------------------------------------------------------

utils::write.csv(choice, file.path(res_dir, "02_06_chosen_resolution.csv"), row.names = FALSE)
data.table::fwrite(cells, file.path(res_dir, "02_06_cell_states.csv.gz"))
utils::write.csv(catalog, file.path(res_dir, "02_06_state_catalog.csv"), row.names = FALSE)
data.table::fwrite(markers, file.path(res_dir, "02_06_state_markers.csv.gz"))
utils::write.csv(mod_tab, file.path(res_dir, "02_06_state_modules.csv"), row.names = FALSE)
utils::write.csv(ref_tab, file.path(res_dir, "02_06_state_reference_labels.csv"), row.names = FALSE)
utils::write.csv(comp, file.path(res_dir, "02_06_state_composition.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
