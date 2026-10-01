# =============================================================================
# 01_04_compute_intronic_fraction.R
# -----------------------------------------------------------------------------
# Purpose : Per-cell fraction of intronic (non-transcriptomic) UMIs from the
#           Cell Ranger molecule_info (umi_type 0 = intronic, 1 = transcriptomic).
#           A high intronic fraction marks cells that lost cytoplasm (nucleus-
#           dominated transcriptome), a quality signal that UMI / gene / mito
#           metrics do not capture. Annotation only, nothing is filtered here;
#           it is used by the cell filter (01_05).
# Inputs  : <data_raw>/**/per_sample_outs/<id>/sample_molecule_info.h5
#           <data_raw>/metadata/samples.csv
# Outputs : <results>/01_qc/01_04_cell_intronic_fraction.csv.gz
#           <results>/01_qc/01_04_intronic_fraction_per_sample.csv
# Feeds   : Fig S1 (intronic fraction), 01_05 filter
# Runtime : ~5 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(hdf5r))

STAGE  <- "01_qc"
SCRIPT <- "01_04_compute_intronic_fraction"
res_dir <- out_dir("results", STAGE)

samples <- read_sample_sheet()

per_cell <- lapply(seq_len(nrow(samples)), function(i) {
  s <- samples[i, ]
  f <- H5File$new(file.path(dirname(s$h5_path), "sample_molecule_info.h5"), "r")
  on.exit(f$close_all())
  bc   <- f[["barcodes"]][]
  idx  <- f[["barcode_idx"]][] + 1L          # 0-based in the file
  type <- f[["umi_type"]][]
  n_all    <- tabulate(idx, nbins = length(bc))
  n_intron <- tabulate(idx[type == 0L], nbins = length(bc))

  cells <- utils::read.csv(file.path(dirname(s$h5_path), "sample_filtered_barcodes.csv"),
                           header = FALSE)
  cell_bc <- cells[[ncol(cells)]]            # last column holds the barcode
  key <- match(sub("-1$", "", cell_bc), bc)
  stopifnot(!anyNA(key))
  message(sprintf("  %-7s %6s cells", s$sample_id, fmt_n(length(cell_bc))))
  data.frame(barcode = paste0(s$sample_id, "_", cell_bc), sample_id = s$sample_id,
             umis_molinfo = n_all[key], intronic_fraction = n_intron[key] / n_all[key])
})
per_cell <- do.call(rbind, per_cell)

per_sample <- do.call(rbind, lapply(split(per_cell, per_cell$sample_id), function(d) data.frame(
  sample_id = d$sample_id[1],
  median_intronic_fraction = stats::median(d$intronic_fraction),
  p90_intronic_fraction = stats::quantile(d$intronic_fraction, 0.9, names = FALSE))))

data.table::fwrite(per_cell, file.path(res_dir, "01_04_cell_intronic_fraction.csv.gz"))
utils::write.csv(per_sample, file.path(res_dir, "01_04_intronic_fraction_per_sample.csv"),
                 row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
