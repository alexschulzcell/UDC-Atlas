# =============================================================================
# fig_4_osteo_fidelity.R -- Figure 4: osteogenic induction (DRAFT)
# -----------------------------------------------------------------------------
# Panel grammar shared with the other lineage figure: figures/helpers/fidelity_panels.R
# Inputs  : <results>/04_lineage_fidelity/04_01_*.csv(.gz)
#           <results>/02_atlas/02_03_reference_umap_limb_zhang2023.csv.gz
# Outputs : <results>/figures/fig_4_osteo_fidelity.{pdf,png}
# =============================================================================

source(here::here("figures", "helpers", "fidelity_panels.R"))

out <- build_fidelity_sheet("osteo")
save_pub(out$sheet, fig_dir, "fig_4_osteo_fidelity", width = W2, height = 200)
