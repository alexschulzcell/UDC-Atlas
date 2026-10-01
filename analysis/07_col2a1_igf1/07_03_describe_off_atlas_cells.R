# =============================================================================
# 07_03_describe_off_atlas_cells.R
# -----------------------------------------------------------------------------
# Purpose : Describe the patient cells that lie outside the healthy chondro
#           catalogue (07_02): markers and module scores of off-atlas versus
#           on-atlas cells of the SAME sample (one library, so no run effect),
#           the nearest state in the whole atlas, and the association of the
#           mapping score with the intronic fraction (nucleus-like profile,
#). Descriptive; off-atlas exceeds the healthy range only in P1
#, so this is a supplementary description, not a claim of
#           disease states.
# Inputs  : <objects>/07_col2a1_igf1/07_01_col2a1_mapped.rds
#           <results>/07_col2a1_igf1/07_02_patient_off_atlas_cells.csv.gz
#           <references>/gene_sets/*.yaml
# Outputs : <results>/07_col2a1_igf1/07_03_off_atlas_markers.csv.gz  (per sample, off vs on)
#           <results>/07_col2a1_igf1/07_03_off_atlas_modules.csv     (per sample, mean difference)
#           <results>/07_col2a1_igf1/07_03_off_atlas_overview.csv    (per sample: n, nearest atlas states)
#           <results>/07_col2a1_igf1/07_03_mapping_by_intronic.csv   (per sample x intronic decile)
# Feeds   : Fig S6A-B (mapping score vs intronic fraction, off-atlas description)
# Params  : params$col2a1_igf1, params$clustering$markers, params$modules
# Runtime : ~5 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(presto)
})

STAGE  <- "07_col2a1_igf1"
SCRIPT <- "07_03_describe_off_atlas_cells"
res_dir <- out_dir("results", STAGE)
pk <- params$clustering$markers; pmod <- params$modules
min_cells <- params$col2a1_igf1$min_cells_fate_unit

# --- 1. Load -----------------------------------------------------------------

m <- readRDS(file.path(paths$objects, STAGE, "07_01_col2a1_mapped.rds"))
DefaultAssay(m) <- "RNA"
m <- DietSeurat(m, assays = "RNA", layers = c("counts", "data"))
cells <- data.table::fread(file.path(res_dir, "07_02_patient_off_atlas_cells.csv.gz"),
                           data.table = FALSE)
cells <- cells[cells$depth_ok, ]                        # depth-controlled only
m <- m[, cells$barcode]
m$off_atlas <- cells$off_atlas[match(colnames(m), cells$barcode)]
m$sample <- cells$sample[match(colnames(m), cells$barcode)]
cells$intronic_fraction <- m$intronic_fraction[match(cells$barcode, colnames(m))]

# --- 2. Markers: off vs on within each sample -----------------------------------

samples <- names(which(tapply(m$off_atlas, m$sample, sum) >= min_cells))
message("samples with >= ", min_cells, " off-atlas cells: ", paste(samples, collapse = ", "))
geno <- genotype_genes(rownames(m))

markers <- do.call(rbind, lapply(samples, function(s) {
  x <- m[, m$sample == s]
  w <- wilcoxauc(LayerData(x, layer = "data"), ifelse(x$off_atlas, "off", "on"))
  w <- w[w$group == "off" & !w$feature %in% geno, ]
  data.frame(sample = s, gene = w$feature, auc = w$auc, logfc = w$logFC,
             pct_off = w$pct_in, pct_on = w$pct_out, padj = w$padj)
}))
markers$specific <- (markers$auc >= pk$min_auc | markers$auc <= 1 - pk$min_auc) &
  abs(markers$logfc) >= pk$min_logfc
# genes with the same direction in every sample that has off-atlas cells
dir_tab <- tapply(sign(markers$logfc) * markers$specific, markers$gene, function(v) {
  if (length(v) < length(samples)) return(0)
  if (all(v == 1)) 1 else if (all(v == -1)) -1 else 0 })
markers$shared_direction <- unname(dir_tab[markers$gene])

# --- 3. Module scores: off minus on within each sample ---------------------------

set_files <- list.files(file.path(paths$references, "gene_sets"), pattern = "\\.yaml$",
                        full.names = TRUE)
feats <- unlist(lapply(set_files, function(f) {
  set <- tools::file_path_sans_ext(basename(f))
  sigs <- yaml::read_yaml(f)$signatures
  setNames(lapply(sigs, function(z) intersect(unique(unlist(z$genes)), rownames(m))),
           paste0(set, "__", names(sigs)))
}), recursive = FALSE)
feats <- feats[lengths(feats) >= pmod$min_genes_present]
set.seed(params$seed)
m <- AddModuleScore(m, features = feats, name = "mod_", ctrl = pmod$n_ctrl,
                    nbin = pmod$n_bins, seed = params$seed)
sc <- m[[]][, paste0("mod_", seq_along(feats))]; colnames(sc) <- names(feats)

modules <- do.call(rbind, lapply(samples, function(s) {
  ix <- m$sample == s
  off <- ix & m$off_atlas; on <- ix & !m$off_atlas
  data.frame(sample = s, module = names(feats),
             mean_off = colMeans(sc[off, , drop = FALSE]),
             mean_on = colMeans(sc[on, , drop = FALSE]),
             diff = colMeans(sc[off, , drop = FALSE]) - colMeans(sc[on, , drop = FALSE]),
             sd_on = apply(sc[on, , drop = FALSE], 2, sd))
}))
modules$effect_size <- modules$diff / modules$sd_on

# --- 4. Overview: size and nearest atlas states -------------------------------

overview <- do.call(rbind, lapply(split(cells, cells$sample), function(d) {
  off <- d[d$off_atlas, ]
  near <- sort(table(off$full_condition_fate), decreasing = TRUE)
  fate <- sort(table(off$fate), decreasing = TRUE)
  data.frame(sample = d$sample[1], n_depth_ok = nrow(d), n_off_atlas = nrow(off),
             frac_off_atlas = nrow(off) / nrow(d),
             # technical check: nucleus-like profile vs mapping score
             median_intronic_off = median(off$intronic_fraction),
             median_intronic_on = median(d$intronic_fraction[!d$off_atlas]),
             rho_mapping_intronic = cor(d$mapping_score, d$intronic_fraction, method = "spearman"),
             chondro_fates_of_off = paste(sprintf("%s %d", names(fate), fate), collapse = "; "),
             nearest_whole_atlas = paste(sprintf("%s %d", names(near), near), collapse = "; "))
}))
print(overview[, 1:7], digits = 3)

# mapping score along the intronic fraction (deciles within each sample)
by_intronic <- do.call(rbind, lapply(split(cells, cells$sample), function(d) {
  br <- unique(quantile(d$intronic_fraction, seq(0, 1, 0.1)))
  bin <- cut(d$intronic_fraction, br, include.lowest = TRUE)
  do.call(rbind, lapply(split(d, bin), function(x) data.frame(
    sample = d$sample[1], n_cells = nrow(x), median_intronic = median(x$intronic_fraction),
    median_mapping_score = median(x$mapping_score),
    q25_mapping_score = unname(quantile(x$mapping_score, 0.25)),
    q75_mapping_score = unname(quantile(x$mapping_score, 0.75)),
    frac_off_atlas = mean(x$off_atlas))))
}))

top <- markers[markers$specific & markers$shared_direction != 0, ]
top <- top[order(-abs(top$logfc)), ]
message("genes specific in the same direction in all samples with off-atlas cells: ",
        length(unique(top$gene)))
print(head(unique(top[, c("gene", "shared_direction")]), 30))

# --- 5. Write ------------------------------------------------------------------

data.table::fwrite(markers, file.path(res_dir, "07_03_off_atlas_markers.csv.gz"))
utils::write.csv(modules, file.path(res_dir, "07_03_off_atlas_modules.csv"), row.names = FALSE)
utils::write.csv(overview, file.path(res_dir, "07_03_off_atlas_overview.csv"), row.names = FALSE)
utils::write.csv(by_intronic, file.path(res_dir, "07_03_mapping_by_intronic.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
