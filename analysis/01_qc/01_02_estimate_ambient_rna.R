# =============================================================================
# 01_02_estimate_ambient_rna.R
# -----------------------------------------------------------------------------
# Purpose : Estimate and remove ambient RNA with SoupX, once per library (all
#           donors of one GEM well share the same soup). The soup profile comes
#           from the empty droplets of the library-level raw matrix.
# Inputs  : <objects>/01_qc/01_01_{atlas,col2a1}_unfiltered.rds
#           <data_raw>/**/raw_feature_bc_matrix.h5 (library level)
# Outputs : <objects>/01_qc/01_02_soupx_counts.rds       (list: library -> dgCMatrix,
#                                                          corrected counts, all cells)
#           <results>/01_qc/01_02_ambient_per_library.csv  (rho, cells, clusters)
#           <results>/01_qc/01_02_soup_top_genes.csv        (top 25 soup genes per library)
#           <results>/01_qc/01_02_cell_ambient_fraction.csv.gz
# Feeds   : Fig S1 (ambient contamination per library, top soup genes)
# Params  : params$qc$ambient
# Runtime : ~10 min, ~8 GB RAM
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SoupX)
  library(Matrix)
})

STAGE  <- "01_qc"
SCRIPT <- "01_02_estimate_ambient_rna"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
p <- params$qc$ambient

samples <- read_sample_sheet()

# library -> folder that holds the library-level raw matrix
lib_dir <- function(lib) {
  h5 <- samples$h5_path[samples$library == lib][1]
  dirname(dirname(dirname(h5)))              # .../per_sample_outs/<id>/x.h5 -> library root
}

# quick clustering: SoupX uses clusters to avoid over-correcting marker genes
quick_clusters <- function(counts) {
  o <- CreateSeuratObject(counts)
  o <- NormalizeData(o, verbose = FALSE)
  o <- FindVariableFeatures(o, nfeatures = 2000, verbose = FALSE)
  o <- ScaleData(o, verbose = FALSE)
  o <- RunPCA(o, npcs = p$n_pcs, verbose = FALSE)
  o <- FindNeighbors(o, dims = seq_len(p$n_pcs), verbose = FALSE)
  o <- FindClusters(o, resolution = p$cluster_resolution, random.seed = params$seed,
                    verbose = FALSE)
  stats::setNames(as.character(o$seurat_clusters), colnames(o))
}

# Seurat v5 keeps one counts layer per sample; join them into one matrix
objs <- list(atlas  = readRDS(file.path(obj_dir, "01_01_atlas_unfiltered.rds")),
             col2a1 = readRDS(file.path(obj_dir, "01_01_col2a1_unfiltered.rds")))
objs <- lapply(objs, JoinLayers)

corrected <- list(); per_lib <- list(); top_genes <- list(); cell_frac <- list()

for (lib in unique(samples$library)) {
  message("== ", lib)
  obj <- objs[[unique(samples$cohort[samples$library == lib])]]
  cells <- colnames(obj)[obj$library == lib]
  toc <- LayerData(obj, assay = "RNA", layer = "counts")[, cells]
  n_by_sample <- table(obj$sample_id[obj$library == lib])
  message("   cells: ", paste(names(n_by_sample), n_by_sample, sep = "=", collapse = " "))

  # map our prefixed names back to raw barcodes (unique within a library)
  raw_bc <- sub("^[^_]+_", "", colnames(toc))
  stopifnot(!anyDuplicated(raw_bc))

  tod <- read_counts_h5(file.path(lib_dir(lib), "raw_feature_bc_matrix.h5"), "x")
  colnames(tod) <- sub("^x_", "", colnames(tod))
  tod <- tod[rownames(toc), ]

  toc_raw <- toc; colnames(toc_raw) <- raw_bc
  sc <- SoupChannel(tod, toc_raw, calcSoupProfile = TRUE)
  rm(tod); invisible(gc())

  cl <- quick_clusters(toc_raw)
  sc <- setClusters(sc, cl[colnames(toc_raw)])
  sc <- autoEstCont(sc, doPlot = FALSE, forceAccept = TRUE, verbose = FALSE)
  out <- adjustCounts(sc, roundToInt = TRUE, verbose = 0)
  colnames(out) <- colnames(toc)

  rho <- unique(sc$metaData$rho)
  before <- Matrix::colSums(toc); after <- Matrix::colSums(out)
  message(sprintf("   rho = %.3f | %s cells | %d clusters", rho, fmt_n(ncol(toc)),
                  length(unique(cl))))

  corrected[[lib]] <- out
  per_lib[[lib]] <- data.frame(library = lib, rho = rho, n_cells = ncol(toc),
                               n_clusters = length(unique(cl)),
                               median_frac_removed = stats::median(1 - after / before))
  sp <- sc$soupProfile[order(-sc$soupProfile$est), ][1:25, ]
  top_genes[[lib]] <- data.frame(library = lib, rank = 1:25, gene = rownames(sp),
                                 soup_fraction = sp$est)
  cell_frac[[lib]] <- data.frame(barcode = colnames(toc), library = lib,
                                 umi_before = before, umi_after = after,
                                 frac_removed = 1 - after / before)
  rm(sc, toc, toc_raw, out); invisible(gc())
}

saveRDS(corrected, file.path(obj_dir, "01_02_soupx_counts.rds"))
utils::write.csv(do.call(rbind, per_lib), file.path(res_dir, "01_02_ambient_per_library.csv"),
                 row.names = FALSE)
utils::write.csv(do.call(rbind, top_genes), file.path(res_dir, "01_02_soup_top_genes.csv"),
                 row.names = FALSE)
data.table::fwrite(do.call(rbind, cell_frac), file.path(res_dir, "01_02_cell_ambient_fraction.csv.gz"))
sessionInfo_to_log(STAGE, SCRIPT)
