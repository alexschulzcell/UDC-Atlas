# =============================================================================
# fig_s1_qc.R -- Supplementary Figure S1: samples and donor identity (DRAFT, grid style)
# -----------------------------------------------------------------------------
# Inputs  : result tables of stage 01 (see figures/helpers/qc_panels.R)
# Outputs : <results>/figures/fig_s1_qc.{pdf,png}
# Panels  : A  donors and samples
#           B  sex check: XIST vs chrY pseudobulk expression
#           C  donor fingerprint: GSTM1 (common homozygous deletion)
#           D  cells per sample (Cell Ranger calls)
#           E  expression fingerprint (01_07): on/off concordance between atlas
#              samples of different libraries; framed = same donor
#           F  patients: on/off genes supporting each pairing of the four samples
# Moved   : per-cell QC violins -> Fig S3 (height limit 200 mm)
# =============================================================================

source(here::here("figures", "helpers", "qc_panels.R"))

row1 <- cards_row(card(p_meta, "Donors and samples", "A"), card(p_sex, "Sex check", "B"),
                  card(p_gstm1, "GSTM1 fingerprint", "C"), widths = c(1.9, 1, 0.9))
row2 <- card(p_cells, "Cells per sample", "D")
row3 <- cards_row(card(p_fingerprint, "Expression fingerprint (atlas)", "E"),
                  card(p_pairing, "Patient sample pairing", "F"), widths = c(1.5, 1))
sheet <- header("Samples and donor identity") / row1 / plot_spacer() / row2 / plot_spacer() / row3 +
  plot_layout(heights = c(0.05, 0.9, 0.015, 0.9, 0.015, 1.3))
save_pub(sheet, fig_dir, "fig_s1_qc", width = W2, height = 185)
