# =============================================================================
# fig_s3_filtering.R -- Supplementary Figure S3: cell quality and filtering (DRAFT, grid style)
# -----------------------------------------------------------------------------
# Inputs  : result tables of stage 01 (see figures/helpers/qc_panels.R)
# Outputs : <results>/figures/fig_s3_filtering.{pdf,png}
# Panels  : A  per-cell UMIs, genes, % mitochondrial reads and intronic-UMI fraction
#              with the filter thresholds (moved from Fig S1)
#           B  QC landscape: UMIs vs genes, coloured by % mitochondrial reads
#           C  cells removed per sample, by reason
#           D  ambient RNA contamination per library (SoupX)
# =============================================================================

source(here::here("figures", "helpers", "qc_panels.R"))

row1 <- card(p_violins, "Per-cell quality before filtering", "A")
row2 <- card(p_landscape, "QC landscape", "B")
row3 <- cards_row(card(p_removed, "Cells removed, by reason", "C"),
                  card(p_ambient, "Ambient RNA", "D"), widths = c(3.2, 0.9))
sheet <- header("Cell quality and filtering") / row1 / plot_spacer() / row2 / plot_spacer() / row3 +
  plot_layout(heights = c(0.04, 1.9, 0.012, 0.75, 0.012, 0.8))
save_pub(sheet, fig_dir, "fig_s3_filtering", width = W2, height = 200)
