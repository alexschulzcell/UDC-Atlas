# =============================================================================
# table_s2_persistent_donor_genes.R -- Table S2: persistent donor genes
# -----------------------------------------------------------------------------
# Purpose : Export the complete list of persistent donor genes (donor share of
#           the variance >= 50 %, same top donor in all three conditions,
#           mean CPM >= 8) as a supplementary Excel table. Reads result tables
#           only; computes nothing.
# Inputs  : <results>/06_donor_variation/06_01_persistent_donor_genes.csv
# Outputs : <results>/tables/table_s2_persistent_donor_genes.xlsx
# Feeds   : Table S2 (cited with Fig 6D)
# Params  : params$donor_variation (config/params.yaml)
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))

# --- 1. Load -----------------------------------------------------------------

pg <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_01_persistent_donor_genes.csv"))

# --- 2. Arrange --------------------------------------------------------------

tab <- data.frame(
  gene                   = pg$gene,
  top_donor              = pg$top_donor,
  variance_share_donor   = round(pg$frac_donor, 3),
  variance_share_condition = round(pg$frac_condition, 3),
  variance_share_residual = round(pg$frac_residual, 3),
  mean_log2_cpm          = round(pg$mean_logcpm, 2),
  highly_variable        = pg$hvg,
  induction_responsive   = pg$responsive,
  on_off_gene            = pg$onoff)
tab <- tab[order(tab$top_donor, -tab$variance_share_donor), ]

readme <- data.frame(column = names(tab), description = c(
  "Gene symbol (GRCh38-2024-A)",
  "Donor with the largest deviation from the condition mean, the same in all three conditions",
  "Share of the gene's variance explained by donor (pseudobulk, 4 donors x 3 conditions)",
  "Share explained by condition",
  "Residual share (donor x condition)",
  "Mean log2 CPM over the 12 pseudobulk samples",
  "Among the 2,000 highly variable genes",
  "Responsive to induction (pseudobulk edgeR, FDR < 0.05, |log2FC| >= 1)",
  "Clearly on in some samples and absent in others within a library (e.g. deletion polymorphisms)"))

# --- 3. Write ----------------------------------------------------------------

out <- out_dir("results", "tables")
writexl::write_xlsx(list(`Table S2` = tab, README = readme),
                    file.path(out, "table_s2_persistent_donor_genes.xlsx"))
message(sprintf("  wrote Table S2: %d genes", nrow(tab)))
