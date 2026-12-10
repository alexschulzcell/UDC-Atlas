# =============================================================================
# 07_07_simulate_control_numbers.R
# -----------------------------------------------------------------------------
# Purpose : How many healthy control donors are needed, given the donor
#           variation measured in this atlas?
#           (1) Model. Logistic-normal: a donor's cell-state composition is
#               softmax(z), z_k ~ N(m_k, sigma^2) independently, with a state
#               mean m_k and one donor SD sigma shared by all states. Fitted to
#               the cell-state counts of D1-D4 (transferred labels,
#               chondrogenic medium, as in Fig. 4) via centred log-ratios of
#               counts + 0.5: m_k = donor mean, sigma^2 = pooled clr variance /
#               (1 - 1/K), df = 3 (K - 1); chi-square CI. Homogeneity of the
#               per-state variances: Bartlett test. Same sigma per medium on
#               the atlas labels as a check.
#           (2) Monte Carlo: n = 1..n_max controls, further healthy donors and
#               simulated patients (healthy draw, shift_state raised by
#               shift_pp points); cells drawn multinomially with the observed
#               cell numbers. Rules: Fig. 4 (n = 1: >= 5 points and 2-fold;
#               n >= 2: >= 5 points beyond the range), strict range, 95%
#               prediction interval on the logit scale; one and two patients.
#           (3) Parametric bootstrap (refit to 4 simulated donors).
#           (4) Validation against the observed leave-out rates (07_06) and
#               per-state model intervals vs observed donors.
#           (5) Share of healthy donors reaching the patients' DCN+ share.
#           (6) ROC over the tolerance at n = roc_n.
#           Descriptive; n = 4 donors.
# Inputs  : <results>/07_col2a1_igf1/07_04_fate_composition.csv
#           <results>/07_col2a1_igf1/07_06_false_alarm_curve.csv
#           <results>/06_donor_variation/06_01_fate_composition.csv
# Outputs : <results>/07_col2a1_igf1/07_07_fit.csv, 07_07_sigma_by_medium.csv,
#           07_07_curves.csv, 07_07_validation.csv, 07_07_model_check.csv,
#           07_07_patient_tail.csv, 07_07_roc.csv
# Feeds   : Additional file 2, Fig S5a-c; Additional file 3, sheet F
# Params  : params$col2a1_igf1$single_donor_comparison, params$col2a1_igf1$control_numbers
# Runtime : ~10 min
# =============================================================================

source(here::here("R", "setup.R"))
STAGE   <- "07_col2a1_igf1"
out <- out_dir("results", STAGE)
set.seed(42)

sd_ <- params$col2a1_igf1$single_donor_comparison
cn  <- params$col2a1_igf1$control_numbers
MIN_PP <- sd_$min_pp / 100; MIN_FOLD <- sd_$min_fold; PSEUDO <- sd_$pseudocount
N_MAX <- cn$n_max; PC <- cn$pi_pseudocount_cells

# ---- data -----------------------------------------------------------------------------------------
co <- utils::read.csv(file.path(paths$results, "07_col2a1_igf1", "07_04_fate_composition.csv"))
co <- co[co$label_set == "transferred", ]
keep <- names(which(tapply(co$frac, co$fate, max) >= sd_$min_frac_any))   # the 8 states of Fig. 4 / S5
h <- co[co$kind == "healthy", ]
X <- tapply(h$n, list(h$unit, h$fate), sum); X[is.na(X)] <- 0
X <- cbind(X[, keep], other = rowSums(X[, setdiff(colnames(X), keep), drop = FALSE]))
N_OBS <- rowSums(X); K <- ncol(X); S <- seq_along(keep)
SHIFT <- match(cn$shift_state, colnames(X))

# ---- (1) logistic-normal fit ----------------------------------------------------------------------
clr <- function(X) { L <- log(X + PC); L - rowMeans(L) }
fit_ln <- function(X) {
  C <- clr(X); k <- ncol(X); df <- (nrow(X) - 1) * (k - 1)
  v <- sum(sweep(C, 2, colMeans(C))^2) / df                 # pooled clr variance
  list(m = colMeans(C), sigma = sqrt(v * k / (k - 1)), df = df)
}
fit <- fit_ln(X)
ci <- fit$sigma * sqrt(fit$df / stats::qchisq(c(0.975, 0.025), fit$df))
C <- clr(X)
bt <- stats::bartlett.test(as.vector(C), factor(rep(colnames(X), each = nrow(X))))
utils::write.csv(data.frame(term = c("sigma", paste0("m_", colnames(X))), estimate = c(fit$sigma, fit$m),
                            lo = c(ci[1], rep(NA, K)), hi = c(ci[2], rep(NA, K)),
                            df = c(fit$df, rep(NA, K)), bartlett_p = c(bt$p.value, rep(NA, K))),
                 file.path(out, "07_07_fit.csv"), row.names = FALSE)
cat(sprintf("sigma = %.2f (95%% CI %.2f-%.2f, df %d); Bartlett p = %.2f\n", fit$sigma, ci[1], ci[2], fit$df, bt$p.value))

fc <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_01_fate_composition.csv"))
by_med <- do.call(rbind, lapply(split(fc, fc$condition), function(d) {
  Xm <- tapply(d$n_cells, list(d$donor, d$fate), sum); Xm[is.na(Xm)] <- 0
  f <- fit_ln(Xm); c2 <- f$sigma * sqrt(f$df / stats::qchisq(c(0.975, 0.025), f$df))
  data.frame(medium = d$condition[1], labels = "atlas", n_states = ncol(Xm), sigma = f$sigma, lo = c2[1], hi = c2[2])
}))
by_med <- rbind(by_med, data.frame(medium = "chondro", labels = "transferred (Fig. 4)", n_states = K,
                                   sigma = fit$sigma, lo = ci[1], hi = ci[2]))
utils::write.csv(by_med, file.path(out, "07_07_sigma_by_medium.csv"), row.names = FALSE)
print(by_med, digits = 3)

# ---- (2) Monte Carlo --------------------------------------------------------------------------------
rcomp <- function(R, mod) {
  z <- matrix(stats::rnorm(R * K, rep(mod$m, each = R), mod$sigma), R, K)
  e <- exp(z - apply(z, 1, max)); e / rowSums(e)
}
rcells <- function(Q, N) {                                  # multinomial counts -> fractions
  R <- nrow(Q); x <- matrix(0, R, K); left <- N; rest <- rep(1, R)
  for (k in seq_len(K - 1)) {
    pk <- pmin(1, pmax(0, ifelse(rest > 1e-15, Q[, k] / rest, 0)))
    x[, k] <- stats::rbinom(R, left, pk); left <- left - x[, k]; rest <- rest - Q[, k]
  }
  x[, K] <- left
  list(f = x / N, N = N)
}
draw <- function(R, mod, shift = 0) {
  Q <- rcomp(R, mod)
  if (shift > 0) {
    new <- pmin(1, Q[, SHIFT] + shift)
    Q[, -SHIFT] <- Q[, -SHIFT] * ((1 - new) / pmax(1 - Q[, SHIFT], 1e-12)); Q[, SHIFT] <- new
  }
  rcells(Q, sample(N_OBS, R, replace = TRUE))
}
lgt <- function(d) { x <- d$f * d$N; log((x + PC) / (d$N - x + PC)) }

simulate <- function(mod, R, tol = MIN_PP) {
  ctrl <- lapply(seq_len(N_MAX), function(i) draw(R, mod))
  new1 <- draw(R, mod); new2 <- draw(R, mod)
  pats <- lapply(cn$shift_pp, function(d) list(draw(R, mod, d / 100), draw(R, mod, d / 100)))
  lo <- hi <- ctrl[[1]]$f; s1 <- s2 <- 0 * lo
  res <- list()
  for (n in seq_len(N_MAX)) {
    if (n > 1) { lo <- pmin(lo, ctrl[[n]]$f); hi <- pmax(hi, ctrl[[n]]$f) }
    L <- lgt(ctrl[[n]]); s1 <- s1 + L; s2 <- s2 + L^2
    rule <- function(d) {                                   # +1 above, -1 below, 0 none
      x <- d$f
      if (n == 1) {
        f <- (x + PSEUDO) / (lo + PSEUDO)
        up <- (x - lo) >= tol & f >= MIN_FOLD; dn <- (lo - x) >= tol & f <= 1 / MIN_FOLD
      } else { up <- (x - hi) >= tol; dn <- (lo - x) >= tol }
      up * 1 - dn * 1
    }
    strict <- function(d) (d$f > hi) * 1 - (d$f < lo) * 1
    pint <- function(d) {
      if (n < 2) return(0 * d$f)
      m <- s1 / n; v <- pmax((s2 - n * m^2) / (n - 1), 1e-8)
      half <- stats::qt(1 - (1 - cn$pi_level) / 2, n - 1) * sqrt(v * (1 + 1 / n))
      Lx <- lgt(d); (Lx > m + half) * 1 - (Lx < m - half) * 1
    }
    for (r in c("rule", "strict", "pi")) {
      fn <- switch(r, rule = rule, strict = strict, pi = pint)
      c1 <- fn(new1)[, S, drop = FALSE]; c2 <- fn(new2)[, S, drop = FALSE]
      res[[length(res) + 1]] <- data.frame(n = n, rule = r, metric = c("fa_state", "fa_any", "fa_two_same"),
        value = c(mean(c1 != 0), mean(rowSums(c1 != 0) > 0), mean(c1 != 0 & c1 == c2)))
      for (j in seq_along(cn$shift_pp)) {
        a <- fn(pats[[j]][[1]])[, SHIFT] == 1; b <- fn(pats[[j]][[2]])[, SHIFT] == 1
        res[[length(res) + 1]] <- data.frame(n = n, rule = r,
          metric = paste0(c("power_one_", "power_two_"), cn$shift_pp[j]), value = c(mean(a), mean(a & b)))
      }
    }
  }
  do.call(rbind, res)
}

pat <- co[co$kind == "patient" & co$fate == cn$shift_state, c("unit", "frac")]
tail_share <- function(mod, R) { hz <- draw(R, mod)$f[, SHIFT]; vapply(pat$frac, function(v) mean(hz >= v), 0) }

est <- simulate(fit, cn$reps)
tail_est <- tail_share(fit, 1e6)

# ---- (3) parametric bootstrap ----------------------------------------------------------------------
boot <- vector("list", cn$boot); tails <- matrix(NA, cn$boot, nrow(pat)); sig_b <- numeric(cn$boot)
for (b in seq_len(cn$boot)) {
  Q <- rcomp(length(N_OBS), fit)
  Xb <- t(vapply(seq_along(N_OBS), function(i) as.numeric(stats::rmultinom(1, N_OBS[i], Q[i, ])), numeric(K)))
  fb <- fit_ln(Xb); sig_b[b] <- fb$sigma
  boot[[b]] <- cbind(simulate(fb, cn$boot_reps), b = b)
  tails[b, ] <- tail_share(fb, 2e4)
}
boot <- do.call(rbind, boot)
band <- stats::aggregate(value ~ n + rule + metric, boot, function(v) stats::quantile(v, c(0.025, 0.975)))
band <- data.frame(band[, 1:3], lo = band$value[, 1], hi = band$value[, 2])
curves <- merge(est, band, by = c("n", "rule", "metric"))
curves <- curves[order(curves$rule, curves$metric, curves$n), ]
utils::write.csv(curves, file.path(out, "07_07_curves.csv"), row.names = FALSE)
cat(sprintf("bootstrap sigma: median %.2f, 95%% %.2f-%.2f\n", stats::median(sig_b),
            stats::quantile(sig_b, 0.025), stats::quantile(sig_b, 0.975)))

tl <- data.frame(unit = pat$unit, frac = pat$frac, share_healthy_at_least = tail_est,
                 lo = apply(tails, 2, stats::quantile, 0.025), hi = apply(tails, 2, stats::quantile, 0.975))
utils::write.csv(tl, file.path(out, "07_07_patient_tail.csv"), row.names = FALSE)
print(tl, digits = 3)

# ---- (4) validation -----------------------------------------------------------------------------
obs <- utils::read.csv(file.path(paths$results, "07_col2a1_igf1", "07_06_false_alarm_curve.csv"))
obs <- obs[obs$source == "empirical" & obs$rule %in% c("rule", "strict"), c("k", "rule", "rate_state", "rate_any")]
val <- merge(obs, curves[curves$metric == "fa_state", c("n", "rule", "value", "lo", "hi")],
             by.x = c("k", "rule"), by.y = c("n", "rule"))
names(val) <- c("k", "rule", "observed", "observed_any", "simulated", "sim_lo", "sim_hi")
utils::write.csv(val, file.path(out, "07_07_validation.csv"), row.names = FALSE)
print(val, digits = 3)

hs <- draw(2e5, fit)$f
mc <- data.frame(fate = colnames(X)[S], model_median = apply(hs[, S], 2, stats::median),
                 q025 = apply(hs[, S], 2, stats::quantile, 0.025), q25 = apply(hs[, S], 2, stats::quantile, 0.25),
                 q75 = apply(hs[, S], 2, stats::quantile, 0.75), q975 = apply(hs[, S], 2, stats::quantile, 0.975))
mc <- merge(co[co$fate %in% keep, c("fate", "kind", "unit", "frac")], mc, by = "fate")
utils::write.csv(mc, file.path(out, "07_07_model_check.csv"), row.names = FALSE)
hk <- mc[mc$kind == "healthy", ]
cat(sprintf("healthy values inside the model's central 95%%: %d of %d\n",
            sum(hk$frac >= hk$q025 & hk$frac <= hk$q975), nrow(hk)))

# ---- (6) ROC over the tolerance ------------------------------------------------------------------
roc <- do.call(rbind, lapply(cn$roc_tolerance_pp, function(t) {
  r <- simulate(fit, cn$boot_reps * 2, tol = t / 100)
  r <- r[r$n %in% cn$roc_n & r$rule == "rule" & r$metric %in% c("fa_state", "fa_two_same",
         paste0("power_one_", cn$shift_pp), paste0("power_two_", cn$shift_pp)), ]
  cbind(tolerance_pp = t, r)
}))
utils::write.csv(roc, file.path(out, "07_07_roc.csv"), row.names = FALSE)

sessionInfo_to_log()
