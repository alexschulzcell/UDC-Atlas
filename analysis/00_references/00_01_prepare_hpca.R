# =============================================================================
# 00_01_prepare_hpca.R
# -----------------------------------------------------------------------------
# Purpose : Fetch the Human Primary Cell Atlas reference (celldex; Mabbott et
#           al. 2013) and store it as a SingleR-ready object with a fixed
#           version, so every run uses the same reference.
# Inputs  : celldex::HumanPrimaryCellAtlasData() (local gypsum cache or download)
# Outputs : <objects>/00_references/00_01_hpca.rds       (SummarizedExperiment)
#           <results>/00_references/00_01_hpca_labels.csv
# Feeds   : 02_03 annotation
# Runtime : < 1 min (cached)
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(celldex))

STAGE  <- "00_references"
SCRIPT <- "00_01_prepare_hpca"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)

hpca <- celldex::HumanPrimaryCellAtlasData()
S4Vectors::metadata(hpca)$source <- "celldex::HumanPrimaryCellAtlasData (Mabbott et al. 2013)"
S4Vectors::metadata(hpca)$celldex_version <- as.character(packageVersion("celldex"))

saveRDS(hpca, file.path(obj_dir, "00_01_hpca.rds"))
utils::write.csv(as.data.frame(table(label.main = hpca$label.main)),
                 file.path(res_dir, "00_01_hpca_labels.csv"), row.names = FALSE)
message(sprintf("  HPCA: %d samples, %d main labels, %d genes",
                ncol(hpca), length(unique(hpca$label.main)), nrow(hpca)))
sessionInfo_to_log(STAGE, SCRIPT)
