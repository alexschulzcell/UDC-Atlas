# =============================================================================
# 07_05_compare_single_donors.R
# -----------------------------------------------------------------------------
# Purpose : Would a single healthy control donor give the same answer as the
#           range of all four? For every patient sample and cell state, the
#           patient is called different from one healthy donor (held-out,
#           transferred labels) when the shares differ by >= min_pp percentage
#           points and >= min_fold-fold, and different from the panel of four
#           when it lies >= min_pp points outside the healthy range. Descriptive.
# Inputs  : <results>/07_col2a1_igf1/07_04_fate_composition.csv
# Outputs : <results>/07_col2a1_igf1/07_05_single_donor_calls.csv
# Feeds   : Fig 4b, c; Additional file 3, sheet E
# Params  : params$col2a1_igf1$single_donor_comparison
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))
STAGE   <- "07_col2a1_igf1"
res_dir <- out_dir("results", STAGE)

sd <- params$col2a1_igf1$single_donor_comparison
MIN_PP <- sd$min_pp; MIN_FOLD <- sd$min_fold; PSEUDO <- sd$pseudocount; MIN_FRAC_ANY <- sd$min_frac_any

co <- utils::read.csv(file.path(paths$results, "07_col2a1_igf1", "07_04_fate_composition.csv"))
co <- co[co$label_set == "transferred", ]
keep <- names(which(tapply(co$frac, co$fate, max) >= MIN_FRAC_ANY))
co <- co[co$fate %in% keep, ]
h <- co[co$kind == "healthy", ]; p <- co[co$kind == "patient", ]

single <- merge(p[, c("unit", "fate", "frac")], h[, c("unit", "fate", "frac")], by = "fate", suffixes = c("", "_ref"))
names(single)[names(single) == "unit"] <- "sample"; names(single)[names(single) == "unit_ref"] <- "reference"
fold <- (single$frac + PSEUDO) / (single$frac_ref + PSEUDO)
single$different <- abs(single$frac - single$frac_ref) * 100 >= MIN_PP & (fold >= MIN_FOLD | fold <= 1 / MIN_FOLD)
single$direction <- ifelse(single$different, ifelse(single$frac > single$frac_ref, "higher", "lower"), "same")

rg <- aggregate(frac ~ fate, h, function(v) c(lo = min(v), hi = max(v)))
rg <- data.frame(fate = rg$fate, lo = rg$frac[, "lo"], hi = rg$frac[, "hi"])
pan <- merge(p[, c("unit", "fate", "frac")], rg, by = "fate")
names(pan)[names(pan) == "unit"] <- "sample"
pan$different <- (pan$frac - pan$hi) * 100 >= MIN_PP | (pan$lo - pan$frac) * 100 >= MIN_PP
pan$direction <- ifelse(pan$different, ifelse(pan$frac > pan$hi, "higher", "lower"), "same")
pan$reference <- "range"; pan$frac_ref <- NA

res <- rbind(single[, c("sample", "fate", "reference", "frac", "frac_ref", "different", "direction")],
             pan[, c("sample", "fate", "reference", "frac", "frac_ref", "different", "direction")])
utils::write.csv(res, file.path(res_dir, "07_05_single_donor_calls.csv"), row.names = FALSE)
print(stats::xtabs(different ~ fate + reference, res))
print(stats::aggregate(different ~ reference, res, sum))

sessionInfo_to_log()
