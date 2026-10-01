# =============================================================================
# table_s1_module_gene_sets.R -- Table S1: gene modules used for module scores
# -----------------------------------------------------------------------------
# Purpose : Export the curated gene modules (genes, genes present in the data,
#           role, display name, source) as a supplementary Excel table. Reads
#           result tables only; computes nothing.
# Inputs  : <results>/02_atlas/02_04_signature_catalog.csv
#           config/labels.yaml (display names)
# Outputs : <results>/tables/table_s1_module_gene_sets.xlsx
# Feeds   : Table S1 (cited with Fig 2C, 3E, 4E, 6E, S6B)
# Params  : params$modules (config/params.yaml)
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))

# --- 1. Load -----------------------------------------------------------------

cat_tab <- utils::read.csv(file.path(paths$results, "02_atlas", "02_04_signature_catalog.csv"))

# --- 2. Arrange --------------------------------------------------------------

tab <- data.frame(
  module         = cat_tab$signature,
  display_name   = lab_of(cat_tab$signature, "modules"),
  module_set     = cat_tab$set,
  role           = cat_tab$role,
  n_genes        = cat_tab$n_genes,
  n_genes_present = cat_tab$n_present,
  scored         = cat_tab$scored,
  genes          = cat_tab$genes,
  genes_not_detected = cat_tab$missing,
  source         = cat_tab$source)
tab <- tab[order(tab$module_set, tab$module), ]

readme <- data.frame(column = names(tab), description = c(
  "Internal module identifier (<set>__<name>)",
  "Name used in the figures",
  "Module collection the module belongs to",
  "Role of the module in its collection (e.g. intended programme, drift / response)",
  "Genes in the curated module",
  "Genes present in the atlas count matrix",
  sprintf("Scored with Seurat AddModuleScore (requires >= %d genes present)", params$modules$min_genes_present),
  "Genes of the module (space-separated)",
  "Genes of the module not present in the atlas count matrix",
  "Source of the gene list"))

# --- 3. Write ----------------------------------------------------------------

out <- out_dir("results", "tables")
writexl::write_xlsx(list(`Table S1` = tab, README = readme),
                    file.path(out, "table_s1_module_gene_sets.xlsx"))
message(sprintf("  wrote Table S1: %d modules", nrow(tab)))
