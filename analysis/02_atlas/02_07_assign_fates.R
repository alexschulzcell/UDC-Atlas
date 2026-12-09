# =============================================================================
# 02_07_assign_fates.R
# -----------------------------------------------------------------------------
# Purpose : Attach the curated fate names (config/state_names.yaml) to every
#           cell and tabulate fate composition per donor and condition, both
#           without the low-complexity class (primary) and with it
#           (sensitivity).
# Inputs  : <results>/02_atlas/02_06_cell_states.csv.gz
#           <results>/02_atlas/02_01_embeddings.csv.gz
#           config/state_names.yaml
# Outputs : <results>/02_atlas/02_07_cell_fates.csv.gz
#           <results>/02_atlas/02_07_fate_composition.csv   (donor x condition x fate)
#           <results>/02_atlas/02_07_fate_table.csv         (fate id, label, class, markers)
# Feeds   : Fig 2, Fig 3b (donor x state, via 06_01), Fig 4
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))

STAGE  <- "02_atlas"
SCRIPT <- "02_07_assign_fates"
res_dir <- out_dir("results", STAGE)

names_cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
cells <- data.table::fread(file.path(res_dir, "02_06_cell_states.csv.gz"), data.table = FALSE)
emb   <- data.table::fread(file.path(res_dir, "02_01_embeddings.csv.gz"), data.table = FALSE)

missing <- setdiff(unique(cells$state), names(names_cfg$states))
if (length(missing)) stop("states without a curated name: ", paste(missing, collapse = ", "))

fate_tab <- do.call(rbind, lapply(names(names_cfg$fates), function(f) {
  x <- names_cfg$fates[[f]]
  data.frame(fate = f, label = x$label, class = x$class,
             markers = paste(unlist(x$markers), collapse = " "))
}))

cells$fate <- unlist(names_cfg$states[cells$state])
cells$fate_class <- fate_tab$class[match(cells$fate, fate_tab$fate)]
cells <- merge(cells, emb[, c("barcode", "donor", "umap_harmony_1", "umap_harmony_2")],
               by = "barcode")

tab <- function(d, set) {
  t <- as.data.frame(table(condition = d$condition, donor = d$donor, fate = d$fate))
  t <- t[t$Freq > 0 | t$fate %in% unique(d$fate), ]
  t$frac <- t$Freq / ave(t$Freq, t$condition, t$donor, FUN = sum)
  t$set <- set
  t
}
comp <- rbind(tab(cells[cells$fate_class != "low_complexity", ], "primary_without_low_complexity"),
              tab(cells, "all_cells"))

data.table::fwrite(cells, file.path(res_dir, "02_07_cell_fates.csv.gz"))
utils::write.csv(comp, file.path(res_dir, "02_07_fate_composition.csv"), row.names = FALSE)
utils::write.csv(fate_tab, file.path(res_dir, "02_07_fate_table.csv"), row.names = FALSE)
message(sprintf("  %s cells, %d fates (%d low-complexity cells)", fmt_n(nrow(cells)),
                length(unique(cells$fate)), sum(cells$fate_class == "low_complexity")))
sessionInfo_to_log(STAGE, SCRIPT)
