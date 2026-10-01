# =============================================================================
# 07_06_compare_short_report_states.R
# -----------------------------------------------------------------------------
# Purpose : Relate the 12 cell states of the COL2A1 short report (Schulz et al.
#           2026, Fig 3; per-cell table in <references>) to this project:
#           (1) which cells of each state pass the QC applied here (01_05
#           intronic / mitochondrial / doublet filters, 01_06 fragments), and
#           (2) which atlas fate the retained cells are transferred to, with
#           mapping score and off-atlas share (07_02). Descriptive.
# Inputs  : <references>/<params$col2a1_igf1$short_report_states>
#           <results>/01_qc/01_05_cell_qc_status.csv.gz
#           <results>/01_qc/01_06_cell_fragment_flag.csv.gz
#           <results>/07_col2a1_igf1/07_02_patient_off_atlas_cells.csv.gz
# Outputs : <results>/07_col2a1_igf1/07_06_short_report_qc.csv      (state x QC status)
#           <results>/07_col2a1_igf1/07_06_short_report_fates.csv   (state x atlas fate)
#           <results>/07_col2a1_igf1/07_06_short_report_summary.csv (per state)
# Feeds   : Fig S6D-E
# Params  : params$col2a1_igf1
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))

STAGE  <- "07_col2a1_igf1"
SCRIPT <- "07_06_compare_short_report_states"
res_dir <- out_dir("results", STAGE)
pc <- params$col2a1_igf1

sr <- utils::read.csv(file.path(paths$references, pc$short_report_states))
qc <- data.table::fread(file.path(paths$results, "01_qc", "01_05_cell_qc_status.csv.gz"),
                        data.table = FALSE)
fr <- data.table::fread(file.path(paths$results, "01_qc", "01_06_cell_fragment_flag.csv.gz"),
                        data.table = FALSE)
pat <- data.table::fread(file.path(res_dir, "07_02_patient_off_atlas_cells.csv.gz"),
                         data.table = FALSE)

# --- 1. QC status of every short-report cell ------------------------------------

sr$qc_status <- qc$qc_status[match(sr$barcode, qc$barcode)]
frag <- fr$fragment[match(sr$barcode, fr$barcode)]
sr$qc_status[sr$qc_status == "kept" & frag %in% TRUE] <- "fragment"
sr$qc_status[is.na(sr$qc_status)] <- "not_in_cell_calls"
qc_tab <- as.data.frame(table(state = sr$short_report_state, qc_status = sr$qc_status))

# --- 2. Atlas fate of the retained cells ----------------------------------------

m <- merge(sr, pat[, c("barcode", "fate", "mapping_score", "off_atlas", "depth_ok")],
           by = "barcode")
fate_tab <- as.data.frame(table(state = m$short_report_state, fate = m$fate))
fate_tab <- fate_tab[fate_tab$Freq > 0, ]

summ <- do.call(rbind, lapply(split(sr, sr$short_report_state), function(d) {
  x <- m[m$short_report_state == d$short_report_state[1], ]
  top <- sort(table(x$fate), decreasing = TRUE)
  data.frame(state = d$short_report_state[1], n_cells = nrow(d),
             frac_all_short_report = nrow(d) / nrow(sr),
             n_retained = nrow(x), frac_retained = nrow(x) / nrow(d),
             frac_high_intronic = mean(d$qc_status == "high_intronic"),
             frac_high_mito = mean(d$qc_status == "high_mito"),
             frac_doublet = mean(d$qc_status == "doublet"),
             top_fate = if (length(top)) names(top)[1] else NA,
             frac_top_fate = if (length(top)) unname(top[1]) / nrow(x) else NA,
             median_mapping_score = if (nrow(x)) median(x$mapping_score) else NA,
             frac_depth_ok = if (nrow(x)) mean(x$depth_ok) else NA,
             frac_off_atlas_depth_ok = if (any(x$depth_ok)) mean(x$off_atlas[x$depth_ok]) else NA)
}))
summ <- summ[order(-summ$n_cells), ]
print(summ[, c("state", "n_cells", "frac_retained", "frac_high_intronic", "frac_high_mito",
               "top_fate", "frac_top_fate", "median_mapping_score")], digits = 2)

utils::write.csv(qc_tab, file.path(res_dir, "07_06_short_report_qc.csv"), row.names = FALSE)
utils::write.csv(fate_tab, file.path(res_dir, "07_06_short_report_fates.csv"), row.names = FALSE)
utils::write.csv(summ, file.path(res_dir, "07_06_short_report_summary.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
