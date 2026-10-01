# Input helpers: sample sheet, 10x matrices, Cell Ranger metrics.

read_sample_sheet <- function() {
  f <- file.path(paths$data_raw, "metadata", "samples.csv")
  s <- utils::read.csv(f, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  # internal lab identifiers never enter the analysis or its outputs
  s <- s[, !startsWith(names(s), "internal_"), drop = FALSE]
  s$h5_path <- file.path(paths$data_raw, s$h5_path)
  missing <- s$sample_id[!file.exists(s$h5_path)]
  if (length(missing)) stop("Missing h5 for: ", paste(missing, collapse = ", "))
  s
}

# Gene-expression count matrix from a Cell Ranger h5 (per-sample filtered).
# Barcodes are prefixed with the sample id so they are unique across libraries.
read_counts_h5 <- function(h5, sample_id) {
  m <- Seurat::Read10X_h5(h5, use.names = TRUE, unique.features = TRUE)
  if (is.list(m)) m <- m[["Gene Expression"]]
  colnames(m) <- paste0(sample_id, "_", colnames(m))
  m
}

# Cell Ranger per-sample metrics_summary.csv -> one named row
read_cellranger_metrics <- function(h5) {
  f <- file.path(dirname(h5), "metrics_summary.csv")
  if (!file.exists(f)) return(NULL)
  m <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  cells <- m[m$Category == "Cells", c("Metric Name", "Metric Value")]
  lib   <- m[m$Category == "Library" & m$`Grouped By` == "Physical library ID",
             c("Metric Name", "Metric Value")]
  v <- c(stats::setNames(cells$`Metric Value`, cells$`Metric Name`),
         stats::setNames(lib$`Metric Value`, paste0("library: ", lib$`Metric Name`)))
  keep <- c("Cells", "Median UMI counts per cell", "Median genes per cell",
            "Confidently mapped reads in cells", "Number of reads in cells",
            "Total genes detected", "library: Sequencing saturation",
            "library: Mean reads per cell")
  v <- v[intersect(keep, names(v))]
  as.data.frame(as.list(stats::setNames(as.numeric(gsub(",", "", v)), names(v))),
                check.names = FALSE)
}
