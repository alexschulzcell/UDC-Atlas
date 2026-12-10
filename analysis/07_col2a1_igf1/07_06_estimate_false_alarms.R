# =============================================================================
# 07_06_estimate_false_alarms.R
# -----------------------------------------------------------------------------
# Purpose : How many healthy controls does a patient comparison need? A HEALTHY
#           donor is compared with every subset of k = 1..3 of the other donors,
#           per cell state, with the rules used for the patients (k = 1: single-
#           donor rule of 07_05; k >= 2: beyond the min-max range by >= min_pp
#           points). Every call is a false alarm, so no ground truth is needed.
#           Also without tolerance (strictly outside the range), next to the
#           distribution-free expectation 2 / (k + 1) for exchangeable donors.
#           Finally, each healthy donor against the other three and each patient
#           sample against all four, as signed distance beyond the range, to
#           compare size and direction of healthy and patient deviations.
#           Descriptive; n = 4 donors, n = 2 patients.
# Inputs  : <results>/07_col2a1_igf1/07_04_fate_composition.csv
# Outputs : <results>/07_col2a1_igf1/07_06_false_alarm_comparisons.csv
#             (held_out, k, subset, fate, frac, lo, hi, excess_pp, call_rule, call_range, call_strict)
#           <results>/07_col2a1_igf1/07_06_false_alarm_curve.csv
#             (k, source, rule, rate_state, rate_any, n_comparisons, n_calls)
#           <results>/07_col2a1_igf1/07_06_beyond_range.csv
#             (unit, kind, reference, fate, frac, lo, hi, signed_pp, call)
# Feeds   : observed leave-out rates for the model check of 07_07 (Fig S5b points)
# Params  : params$col2a1_igf1$single_donor_comparison, params$col2a1_igf1$false_alarm
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))
STAGE   <- "07_col2a1_igf1"
res_dir <- out_dir("results", STAGE)

sd <- params$col2a1_igf1$single_donor_comparison
MIN_PP <- sd$min_pp; MIN_FOLD <- sd$min_fold; PSEUDO <- sd$pseudocount; MIN_FRAC_ANY <- sd$min_frac_any
K_MAX_THEORY <- params$col2a1_igf1$false_alarm$k_max_theory

co <- utils::read.csv(file.path(paths$results, STAGE, "07_04_fate_composition.csv"))
co <- co[co$label_set == "transferred", ]
keep <- names(which(tapply(co$frac, co$fate, max) >= MIN_FRAC_ANY))       # same states as 07_05
co <- co[co$fate %in% keep, ]
h <- co[co$kind == "healthy", ]
M <- tapply(h$frac, list(h$fate, h$unit), sum)                             # state x donor
donors <- colnames(M); fates <- rownames(M)

beyond_pp <- function(x, lo, hi) 100 * pmax(x - hi, lo - x, 0)
signed_pp <- function(x, lo, hi) 100 * ifelse(x > hi, x - hi, ifelse(x < lo, x - lo, 0))

# ---- 1: healthy vs k other healthy donors -------------------------------------------------------
rows <- list()
for (d in donors) {
  others <- setdiff(donors, d)
  for (k in seq_along(others)) {
    for (S in utils::combn(others, k, simplify = FALSE)) {
      x  <- M[, d]
      lo <- apply(M[, S, drop = FALSE], 1, min); hi <- apply(M[, S, drop = FALSE], 1, max)
      call_range  <- beyond_pp(x, lo, hi) >= MIN_PP
      call_strict <- x > hi | x < lo
      if (k == 1) {
        fold <- (x + PSEUDO) / (lo + PSEUDO)
        call_rule <- abs(x - lo) * 100 >= MIN_PP & (fold >= MIN_FOLD | fold <= 1 / MIN_FOLD)
      } else call_rule <- call_range
      rows[[length(rows) + 1]] <- data.frame(held_out = d, k = k, subset = paste(S, collapse = "+"),
        fate = fates, frac = x, lo = lo, hi = hi, excess_pp = beyond_pp(x, lo, hi),
        call_rule = call_rule, call_range = call_range, call_strict = call_strict)
    }
  }
}
cmp <- do.call(rbind, rows); rownames(cmp) <- NULL
utils::write.csv(cmp, file.path(res_dir, "07_06_false_alarm_comparisons.csv"), row.names = FALSE)

summ <- function(rule) {
  v <- cmp[[paste0("call_", rule)]]
  d <- data.frame(cmp[, c("k", "held_out", "subset")], v = v)
  per_comp <- aggregate(v ~ k + held_out + subset, d, any)
  data.frame(k = sort(unique(d$k)), source = "empirical", rule = rule,
             rate_state    = tapply(d$v, d$k, mean),
             rate_any      = tapply(per_comp$v, per_comp$k, mean),
             n_comparisons = tapply(per_comp$v, per_comp$k, length),
             n_calls       = tapply(d$v, d$k, sum))
}
emp  <- do.call(rbind, lapply(c("rule", "range", "strict"), summ))
kk   <- seq_len(K_MAX_THEORY)
theo <- data.frame(k = kk, source = "theory", rule = "strict", rate_state = 2 / (kk + 1), rate_any = NA,
                   n_comparisons = NA, n_calls = NA)
curve <- rbind(emp, theo); rownames(curve) <- NULL
utils::write.csv(curve, file.path(res_dir, "07_06_false_alarm_curve.csv"), row.names = FALSE)

# ---- 2: signed distance beyond the range: healthy vs other three, patients vs all four ------------
hv <- cmp[cmp$k == length(donors) - 1, ]
b_h <- data.frame(unit = hv$held_out, kind = "healthy", reference = hv$subset, fate = hv$fate, frac = hv$frac,
                  lo = hv$lo, hi = hv$hi, signed_pp = signed_pp(hv$frac, hv$lo, hv$hi), call = hv$call_rule)
p <- co[co$kind == "patient", ]
plo <- apply(M, 1, min)[p$fate]; phi <- apply(M, 1, max)[p$fate]
b_p <- data.frame(unit = p$unit, kind = "patient", reference = paste(donors, collapse = "+"), fate = p$fate,
                  frac = p$frac, lo = plo, hi = phi, signed_pp = signed_pp(p$frac, plo, phi),
                  call = beyond_pp(p$frac, plo, phi) >= MIN_PP)
br <- rbind(b_h, b_p); rownames(br) <- NULL
utils::write.csv(br, file.path(res_dir, "07_06_beyond_range.csv"), row.names = FALSE)

print(emp, digits = 3)
print(br[br$call, c("unit", "fate", "signed_pp")], digits = 3)

sessionInfo_to_log()
