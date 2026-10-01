# =============================================================================
# 03_02_predict_developmental_potential.R
# -----------------------------------------------------------------------------
# Purpose : Predict the developmental potential of every atlas cell with
#           CytoTRACE 2 (absolute score 0-1 and potency category; Kang et al.
#           2025), one run per sample so that its kNN smoothing never mixes
#           donors or libraries. A prediction from the transcriptome,
#           not a functional potency test. Summaries follow in 03_03.
# Inputs  : <objects>/01_qc/01_06_atlas_clean.rds         (raw counts)
#           <results>/02_atlas/02_01_embeddings.csv.gz      (cells, samples)
# Outputs : <results>/03_undiff_identity/03_02_cytotrace2_cells.csv.gz
# Feeds   : 03_03 -> Fig 2, Fig S4
# Params  : params$progenitor_features$cytotrace2
# Runtime : ~4 h (CytoTRACE 2 runs single-threaded on Windows; ~40 min per 5,000 cells)
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({ library(Seurat); library(CytoTRACE2) })

STAGE  <- "03_undiff_identity"
SCRIPT <- "03_02_predict_developmental_potential"
res_dir <- out_dir("results", STAGE)
p <- params$progenitor_features$cytotrace2

# --- 1. Load -----------------------------------------------------------------

emb <- data.table::fread(file.path(paths$results, "02_atlas", "02_01_embeddings.csv.gz"),
                         data.table = FALSE)
o <- readRDS(file.path(paths$objects, "01_qc", "01_06_atlas_clean.rds"))
if (length(Layers(o, search = "counts")) > 1) o <- JoinLayers(o)
C <- LayerData(o, layer = "counts")[, emb$barcode]
rm(o); invisible(gc())

# --- 2. CytoTRACE 2, one run per sample --------------------------------------

ct <- do.call(rbind, lapply(split(seq_len(nrow(emb)), emb$sample_id), function(ix) {
  message(sprintf("CytoTRACE 2: %s (%d cells)", emb$sample_id[ix[1]], length(ix)))
  sub <- C[, emb$barcode[ix], drop = FALSE]
  sub <- sub[Matrix::rowSums(sub) > 0, , drop = FALSE]
  r <- cytotrace2(as.data.frame(as.matrix(sub)), species = p$species,
                  batch_size = p$batch_size, smooth_batch_size = p$smooth_batch_size,
                  parallelize_models = FALSE, parallelize_smoothing = FALSE, seed = p$seed)
  data.frame(barcode = rownames(r), sample_id = emb$sample_id[ix[1]],
             ct2_score = r$CytoTRACE2_Score, ct2_potency = as.character(r$CytoTRACE2_Potency),
             ct2_score_preknn = r$preKNN_CytoTRACE2_Score)
}))
stopifnot(setequal(ct$barcode, emb$barcode))

# --- 3. Write ------------------------------------------------------------------

data.table::fwrite(ct, file.path(res_dir, "03_02_cytotrace2_cells.csv.gz"))
sessionInfo_to_log(STAGE, SCRIPT)
