# =============================================================================
# fig_3_chondro_fidelity.R -- Figure 3: chondrogenic induction (DRAFT)
# -----------------------------------------------------------------------------
# Panel grammar shared with the other lineage figure: figures/helpers/fidelity_panels.R
# Inputs  : <results>/04_lineage_fidelity/04_01_*.csv(.gz)
#           <results>/02_atlas/02_03_reference_umap_limb_zhang2023.csv.gz
# Outputs : <results>/figures/fig_3_chondro_fidelity.{pdf,png}
# =============================================================================

source(here::here("figures", "helpers", "fidelity_panels.R"))

out <- build_fidelity_sheet("chondro")
save_pub(out$sheet, fig_dir, "fig_3_chondro_fidelity", width = W2, height = 200)
