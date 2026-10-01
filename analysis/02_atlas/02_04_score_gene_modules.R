# =============================================================================
# 02_04_score_gene_modules.R
# -----------------------------------------------------------------------------
# Purpose : Score every curated signature (reference-independent view of cell
#           identity and fate: MSC/ISCT, kidney/PEC, urothelium, EMT,
#           chondrogenic and osteogenic programmes and their counter-fates,
#           inducer responses) per cell with Seurat::AddModuleScore.
#           Signature names are prefixed with their set ("cartilage__osteogenic"
#           and "bone__osteogenic" are different gene lists).
# Inputs  : <objects>/02_atlas/02_02_atlas_clustered.rds
#           <references>/gene_sets/*.yaml
# Outputs : <results>/02_atlas/02_04_module_scores_cells.csv.gz
#           <results>/02_atlas/02_04_module_scores_by_unit.csv   (donor x condition x cluster means)
#           <results>/02_atlas/02_04_signature_catalog.csv       (set, role, genes, coverage, source)
# Feeds   : Fig 2-4 (module panels), Fig 5-6
# Params  : params$modules
# Runtime : ~10 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "02_atlas"
SCRIPT <- "02_04_score_gene_modules"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
pm <- params$modules

atlas <- readRDS(file.path(obj_dir, "02_02_atlas_clustered.rds"))
atlas <- DietSeurat(atlas, layers = c("counts", "data"), dimreducs = NULL, graphs = NULL)
genes_in_data <- rownames(atlas)

# --- 1. Signature catalogue ----------------------------------------------------

set_files <- list.files(file.path(paths$references, "gene_sets"), pattern = "\\.yaml$",
                        full.names = TRUE)
catalog <- do.call(rbind, lapply(set_files, function(f) {
  set <- tools::file_path_sans_ext(basename(f))
  sigs <- yaml::read_yaml(f)$signatures
  do.call(rbind, lapply(names(sigs), function(s) {
    g <- unique(unlist(sigs[[s]]$genes))
    data.frame(signature = paste0(set, "__", s), set = set, name = s,
               role = sigs[[s]]$role %||% NA, n_genes = length(g),
               n_present = sum(g %in% genes_in_data),
               genes = paste(g, collapse = " "),
               missing = paste(setdiff(g, genes_in_data), collapse = " "),
               source = sigs[[s]]$source %||% NA)
  }))
}))
catalog$scored <- catalog$n_present >= pm$min_genes_present
message(sprintf("  %d signatures from %d sets; %d scorable", nrow(catalog),
                length(set_files), sum(catalog$scored)))

# --- 2. Scores ---------------------------------------------------------------

feats <- lapply(strsplit(catalog$genes[catalog$scored], " "), intersect, genes_in_data)
names(feats) <- catalog$signature[catalog$scored]

set.seed(params$seed)
atlas <- AddModuleScore(atlas, features = feats, name = "mod_", ctrl = pm$n_ctrl,
                        nbin = pm$n_bins, seed = params$seed)
score_cols <- paste0("mod_", seq_along(feats))
scores <- atlas[[]][, score_cols]
colnames(scores) <- names(feats)

md <- atlas[[]]
cells_out <- data.frame(barcode = colnames(atlas), scores, check.names = FALSE)

# donor x condition x cluster means (units with >= min cells)
unit <- interaction(md$donor, md$condition, md$cluster, sep = "|", drop = TRUE)
n_unit <- table(unit)
ok <- names(n_unit)[n_unit >= params$pseudobulk$min_cells_per_unit]
by_unit <- do.call(rbind, lapply(ok, function(u) {
  ix <- unit == u
  p <- strsplit(u, "|", fixed = TRUE)[[1]]
  data.frame(donor = p[1], condition = p[2], cluster = p[3], n_cells = sum(ix),
             t(colMeans(scores[ix, , drop = FALSE])), check.names = FALSE)
}))

# --- 3. Write ----------------------------------------------------------------

data.table::fwrite(cells_out, file.path(res_dir, "02_04_module_scores_cells.csv.gz"))
utils::write.csv(by_unit, file.path(res_dir, "02_04_module_scores_by_unit.csv"), row.names = FALSE)
utils::write.csv(catalog, file.path(res_dir, "02_04_signature_catalog.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
