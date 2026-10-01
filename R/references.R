# Helpers for building reference objects from public downloads (stage 00).
# Sourced by analysis/00_references/00_04 ... 00_07.

# CELLxGENE h5ad -> SingleCellExperiment with the dataset's log-normalised X
# as logcounts and gene symbols (var$feature_name) as rownames. Empty or
# duplicated symbols are dropped (first kept). Needs zellkonverter (R reader,
# no Python).
read_cellxgene_h5ad <- function(path) {
  stopifnot(file.exists(path))
  sce <- zellkonverter::readH5AD(path, reader = "R")
  SummarizedExperiment::assayNames(sce)[1] <- "logcounts"
  sym <- as.character(SummarizedExperiment::rowData(sce)$feature_name)
  if (!length(sym)) stop("var$feature_name missing in ", basename(path))
  bad <- is.na(sym) | sym == "" | duplicated(sym)
  sce <- sce[!bad, ]
  rownames(sce) <- sym[!bad]
  sce
}

# Lean SingleR reference: logcounts + label.main (+ label.fine); unlabelled
# cells dropped.
singler_reference <- function(logcounts, label_main, label_fine = NULL, provenance = NULL) {
  label_main <- as.character(label_main)
  keep <- !is.na(label_main) & nzchar(label_main)
  cd <- S4Vectors::DataFrame(label.main = label_main[keep], row.names = colnames(logcounts)[keep])
  if (!is.null(label_fine)) cd$label.fine <- as.character(label_fine)[keep]
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(logcounts = logcounts[, keep, drop = FALSE]), colData = cd)
  if (!is.null(provenance)) S4Vectors::metadata(sce)$provenance <- provenance
  sce
}

# Approximate UMI counts from a log1p-normalised matrix, kept sparse
# (expm1(0) = 0, so only the non-zero entries change). Used where a source
# ships only log-normalised values (CELLxGENE); the mapping reference needs
# counts to run the same Normalize/HVG/PCA recipe as every other reference.
approx_counts_sparse <- function(logx) {
  x <- methods::as(logx, "CsparseMatrix")
  x@x <- round(expm1(x@x))
  Matrix::drop0(x)
}

# Seurat mapping reference with a stored UMAP model (for MapQuery). Same recipe
# for every reference: LogNormalize, vst HVGs, ScaleData, PCA, UMAP.
seurat_mapref <- function(counts, labels, provenance, pn = params$normalisation,
                          seed = params$seed) {
  labels <- as.character(labels)
  keep <- !is.na(labels) & nzchar(labels)
  so <- Seurat::CreateSeuratObject(counts = counts[, keep, drop = FALSE])
  so$label.main <- labels[keep]
  so <- Seurat::NormalizeData(so, verbose = FALSE)
  so <- Seurat::FindVariableFeatures(so, selection.method = "vst", nfeatures = pn$n_hvg,
                                     verbose = FALSE)
  so <- Seurat::ScaleData(so, verbose = FALSE)
  so <- Seurat::RunPCA(so, npcs = pn$n_pcs, seed.use = seed, verbose = FALSE)
  so <- Seurat::RunUMAP(so, dims = seq_len(pn$n_pcs), return.model = TRUE, seed.use = seed,
                        verbose = FALSE)
  so@misc$provenance <- provenance
  so@misc$label_column <- "label.main"
  so
}

# One-row summary of a built reference, for the Methods
reference_summary <- function(name, sce, so) {
  data.frame(reference = name, n_genes = nrow(sce), n_cells_singler = ncol(sce),
             n_labels_main = length(unique(sce$label.main)),
             n_labels_fine = if ("label.fine" %in% names(SummarizedExperiment::colData(sce)))
               length(unique(sce$label.fine)) else NA,
             n_cells_mapref = ncol(so), provenance = S4Vectors::metadata(sce)$provenance)
}
