# =============================================================================
# 07_04_compare_fate_composition.R
# -----------------------------------------------------------------------------
# Purpose : Place the fate composition of each patient sample within the range
#           of the four healthy donors. Patient fates are transferred labels,
#           and transfer onto a new individual is imperfect (07_02: 40-70 %
#           of held-out healthy cells get their own fate back), so the fair
#           comparison uses transferred labels for the healthy donors too
#           (leave-one-donor-out, 07_02). The healthy donors' own labels are a
#           sensitivity. Depth-controlled cells only. Descriptive.
# Inputs  : <results>/07_col2a1_igf1/07_02_loo_calibration_cells.csv.gz
#           <results>/07_col2a1_igf1/07_02_patient_off_atlas_cells.csv.gz
#           <results>/02_atlas/02_07_fate_table.csv
# Outputs : <results>/07_col2a1_igf1/07_04_fate_composition.csv   (unit x fate, both label sets)
#           <results>/07_col2a1_igf1/07_04_patient_vs_healthy_range.csv
# Feeds   : Fig 4b, Fig S4c; input of 07_05
# Params  : params$col2a1_igf1
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))

STAGE  <- "07_col2a1_igf1"
SCRIPT <- "07_04_compare_fate_composition"
res_dir <- out_dir("results", STAGE)
pc <- params$col2a1_igf1

loo  <- data.table::fread(file.path(res_dir, "07_02_loo_calibration_cells.csv.gz"), data.table = FALSE)
pat  <- data.table::fread(file.path(res_dir, "07_02_patient_off_atlas_cells.csv.gz"), data.table = FALSE)
ftab <- utils::read.csv(file.path(paths$results, "02_atlas", "02_07_fate_table.csv"))
fates <- sort(intersect(ftab$fate[ftab$class != "low_complexity"],
                        unique(c(loo$fate, loo$predicted_fate))))

compo <- function(unit, kind, label_set, lab)
  data.frame(unit = unit, kind = kind, label_set = label_set,
             log_composition(lab, fates, pc$composition_pseudocount))

loo <- loo[loo$depth_ok, ]
pat <- pat[pat$depth_ok, ]
comp <- rbind(
  do.call(rbind, lapply(split(loo, loo$donor), function(d)
    compo(d$donor[1], "healthy", "transferred", d$predicted_fate))),
  do.call(rbind, lapply(split(loo, loo$donor), function(d) {
    d <- d[d$fate_class != "low_complexity", ]
    compo(d$donor[1], "healthy", "own", d$fate) })),
  do.call(rbind, lapply(split(pat, pat$sample), function(d)
    compo(d$sample[1], "patient", "transferred", d$fate))))

# patient position relative to the healthy range (transferred labels)
h <- comp[comp$kind == "healthy" & comp$label_set == "transferred", ]
rng <- do.call(rbind, lapply(split(h, h$fate), function(x)
  data.frame(fate = x$fate[1], healthy_min = min(x$frac), healthy_max = max(x$frac),
             healthy_mean = mean(x$frac))))
p <- merge(comp[comp$kind == "patient", c("unit", "fate", "n", "frac")], rng, by = "fate")
# outside the range only by a margin in absolute fraction, so that a zero
# against a healthy minimum of 0.1 % does not count as "below"
m <- pc$range_min_margin
p$position <- ifelse(p$frac > p$healthy_max + m, "above",
                     ifelse(p$frac < p$healthy_min - m, "below", "within"))
p <- p[order(p$unit, p$fate), ]

wide <- reshape(p[, c("unit", "fate", "frac")], idvar = "fate", timevar = "unit",
                direction = "wide")
print(merge(rng, wide, by = "fate"), digits = 2)

utils::write.csv(comp, file.path(res_dir, "07_04_fate_composition.csv"), row.names = FALSE)
utils::write.csv(p, file.path(res_dir, "07_04_patient_vs_healthy_range.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
