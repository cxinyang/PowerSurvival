# Layer 0: mathematics, fitting and persistence; Layer 1: design formulas.
ALPHA <- 0.025
POWER <- 0.80
Z_ALPHA <- qnorm(1 - ALPHA)
Z_BETA <- qnorm(POWER)
ZBAR <- Z_ALPHA + Z_BETA
WEIB_SHAPE <- 1.2
M_SUPER <- 1e6
B_REP <- 5000L
BETA_PS <- c(0.2, 0.3, -0.3, -0.2, -0.3, 0.2)
THETA_OUT <- c(-0.4, -0.2, 0.1, 0.1, 0.2, -0.3)
PS_FORMULA_SYN <- Z ~ X1 + X2 + X3 + X4 + X5 + X6
GAMMA_FIXED <- 0.25
MASTER_SEED <- 2026L

SETTING_COLUMNS <- c(
  "sp_id", "design", "scenario", "estimand", "r", "phi", "hr", "gamma",
  "p0", "p1", "R2", "rho", "ps_link", "ps_lambda"
)
TRUTH_COLUMNS <- c(
  "ps_id", "omega0", "omega1", "lambda0", "lambda1", "t_dag", "r_real",
  "phi_real",
  "a", "b", "kappa1_beta", "kappa0_beta", "kappa1_true", "kappa0_true",
  "d1", "d0", "dbar1", "dbar0", "d", "p1_real", "p0_real", "p_real",
  "F0_tdag_real", "tau_M", "V_PM", "ratio_Vt_V", "smd_zeta", "pi_l", "pi_u",
  "Delta1", "Delta0", "Delta", "eps", "eps_rel", "eps_ratio",
  "bound_Delta", "bound_eps_beta", "bound_eps_true", "sigma1_true",
  "sigma0_true"
)
FORMULAS <- c("prop", "schoen", "freed", "hl", "kish")
OBS_INPUTS <- c("r_plan", "phi_plan", "a_plan", "b_plan",
                "d1_plan", "d0_plan", "d1_base", "d0_base", "tau_plan",
                "kappa1_plan", "kappa0_plan", "R2_ZX", "vif_kish")
OBS_PLAN <- c(OBS_INPUTS, "d_plan", "d_base", "vif_hl", "V_S_plan",
              "V_prop", "V_hl", "V_kish")
PLAN_COLUMNS <- c(OBS_PLAN, "plan_id",
  paste0("N_", FORMULAS), paste0("asym_power_", FORMULAS),
  as.vector(rbind(paste0("expected_events1_", FORMULAS),
                  paste0("expected_events0_", FORMULAS)))
)
RUN_COLUMNS <- c(
  "run_id", "sp_id", "study", "design", "estimand", "r", "formula", "N", "B",
  "tau_target", "tau_sign", "pair_sp_id"
)
SUMMARY_COLUMNS <- c(
  "ps_version", "reject_rate", "reject_rate_mcse", "reject_rate_conv",
  "reject_rate_conv_mcse", "reject_rate_empse", "coverage", "coverage_mcse",
  "bias", "bias_mcse", "se_ratio", "n_conv", "n_fail", "n_warn", "n_warn_ps",
  "kappa1_hat_mean", "kappa0_hat_mean", "phi_hat_mean"
)
CHAR_COLUMNS <- c("plan_id",
  "sp_id", "run_id", "pair_sp_id", "ps_id", "design", "estimand", "scenario",
  "formula", "ps_version", "cohort", "endpoint", "ps_link", "study",
  "check", "table", "quantity"
)
INT_COLUMNS <- c(
  "B", "n_total", "n_treated", "n_control", "n_conv", "n_fail", "n_warn",
  "n_warn_ps"
)

#' Construct a typed table schema
#' @param columns Character vector of ordered column names.
#' @return Named character vector of read.csv column classes.
make_schema <- function(columns) {
  out <- setNames(rep("numeric", length(columns)), columns)
  out[intersect(columns, CHAR_COLUMNS)] <- "character"
  out[intersect(columns, INT_COLUMNS)] <- "integer"
  out
}
SCHEMA_PS_MODELS <- make_schema(c(
  "ps_id", "ps_link", "ps_lambda", "r", "phi", "omega0", "omega1", "phi_check"
))
SCHEMA_SUPERPOPS <- make_schema(c(
  SETTING_COLUMNS, TRUTH_COLUMNS, PLAN_COLUMNS
))
SCHEMA_COHORTS <- make_schema(c(
  "sp_id", "cohort", "endpoint", "design", "estimand", "r", "n_total",
  "n_treated", "n_control", "t_dag", "tau", "hr", "d1", "d0", "dbar1",
  "dbar0", "F0_tdag", "p_lost", "phi", "a", "b", "kappa1_beta",
  "kappa0_beta", OBS_PLAN, paste0("N_", FORMULAS)
))
SCHEMA_RUNS <- make_schema(RUN_COLUMNS)
SCHEMA_SUMMARY <- make_schema(unique(c(
  RUN_COLUMNS, SUMMARY_COLUMNS, names(SCHEMA_SUPERPOPS), names(SCHEMA_COHORTS)
)))
SCHEMA_CHECKS <- make_schema(c(
  "sp_id", "scenario", "estimand", "r", "phi", "hr", "check", "value",
  "threshold"
))
SCHEMA_TABLES <- make_schema(c(
  "table", "scenario", "design", "estimand", "formula", "endpoint",
  "r", "phi", "hr", "quantity", "ps_version", "value"
))
REPLICATE_COLUMNS <- c(
  "b", "seed", "N", "n1", "events1", "events0", "tau_est", "se_est",
  "fail_est", "warn_est", "warn_ps", "tau_true", "se_true", "fail_true",
  "warn_true", "kappa1_hat", "kappa0_hat", "phi_hat"
)

#' Calculate overlap under a Beta propensity distribution
#' @param a Positive numeric Beta shape parameter.
#' @param b Positive numeric Beta shape parameter.
#' @return Numeric overlap coefficient phi in (0, 1).
overlap_from_beta <- function(a, b) {
  stopifnot(a > 0, b > 0)
  r <- a / (a + b)
  -expm1(lgamma(a + b + 1) - lgamma(a + 1) - lgamma(b + 1) +
           a * log(r) + b * log1p(-r))
}

#' Solve Beta parameters from treatment prevalence and overlap
#' @param r Numeric treated proportion in (0, 1).
#' @param phi Numeric overlap coefficient in (0, 1).
#' @return List a, b: positive Beta shape parameters.
beta_from_overlap <- function(r, phi) {
  stopifnot(r > 0, r < 1, phi > 0, phi < 1)
  f <- function(x) overlap_from_beta(r * exp(x), (1 - r) * exp(x)) - phi
  s <- exp(uniroot(f, c(-10, 15), tol = 1e-12)$root)
  list(a = r * s, b = (1 - r) * s)
}

#' Calculate overlap from propensity scores
#' @param e Numeric vector of propensity scores in [0, 1].
#' @param r Numeric reference treated proportion in (0, 1).
#' @return Numeric overlap coefficient phi.
overlap_from_ps <- function(e, r = mean(e)) {
  stopifnot(r > 0, r < 1, all(is.finite(e)), all(e >= 0 & e <= 1))
  mean(pmin(e / r, (1 - e) / (1 - r)))
}

#' Calculate Beta arm design effects
#' @param a Numeric Beta shape, or NA for RCT.
#' @param b Numeric Beta shape, or NA for RCT.
#' @param estimand Character ATE, ATO, ATT, or RCT.
#' @return Named numeric vector kappa1, kappa0; Inf for divergent moments.
design_effect_beta <- function(a, b, estimand) {
  if (estimand == "RCT") return(c(kappa1 = 1, kappa0 = 1))
  stopifnot(a > 0, b > 0)
  s <- a + b
  r <- a / s
  ans <- switch(estimand,
    ATE = c(if (a > 1) r * (s - 1) / (a - 1) else Inf,
            if (b > 1) (1 - r) * (s - 1) / (b - 1) else Inf),
    ATO = c((b + 1) * (s + 1) / (b * (s + 2)),
            (a + 1) * (s + 1) / (a * (s + 2))),
    ATT = c(1, if (b > 1) b * (a + 1) / (a * (b - 1)) else Inf),
    stop("Unknown estimand: ", estimand)
  )
  setNames(ans, c("kappa1", "kappa0"))
}

#' Calculate target population weight coefficients of variation
#' @param a Numeric Beta shape, or NA for RCT.
#' @param b Numeric Beta shape, or NA for RCT.
#' @param estimand Character ATE, ATO, ATT, or RCT.
#' @return Named numeric vector sigma1, sigma0; Inf for divergent moments.
weight_cv_beta <- function(a, b, estimand) {
  if (estimand == "RCT") return(c(sigma1 = 0, sigma0 = 0))
  stopifnot(a > 0, b > 0)
  s <- a + b
  v <- switch(estimand,
    ATE = c(if (a > 2) b / ((a - 2) * (s - 1)) else Inf,
            if (b > 2) a / ((b - 2) * (s - 1)) else Inf),
    ATO = c((a + 1) / ((b + 1) * (s + 3)),
            (b + 1) / ((a + 1) * (s + 3))),
    ATT = c(0, if (b > 2) s / ((a + 1) * (b - 2)) else Inf),
    stop("Unknown estimand: ", estimand)
  )
  setNames(sqrt(v), c("sigma1", "sigma0"))
}

#' Evaluate the target population tilting function
#' @param e Numeric propensity vector in [0, 1].
#' @param estimand Character ATE, ATO, ATT, or RCT.
#' @return Numeric target weights h, one per score.
tilting_function <- function(e, estimand) {
  switch(estimand, ATE = rep(1, length(e)), RCT = rep(1, length(e)),
         ATT = e, ATO = e * (1 - e), stop("Unknown estimand"))
}

#' Normalize balancing weights within treatment arms
#' @param e Numeric propensity vector in [0, 1].
#' @param Z Integer binary treatment vector of matching length.
#' @param estimand Character ATE, ATO, ATT, or RCT.
#' @return Numeric balancing weights w with each arm mean equal to one.
balancing_weights <- function(e, Z, estimand) {
  if (estimand == "RCT") return(rep(1, length(Z)))
  stopifnot(length(e) == length(Z), all(is.finite(e)),
            all(e >= 0 & e <= 1), all(Z %in% 0:1), length(unique(Z)) == 2)
  raw <- switch(estimand,
    ATE = 1 / ifelse(Z == 1, e, 1 - e),
    ATO = ifelse(Z == 1, 1 - e, e),
    ATT = ifelse(Z == 1, 1, e / (1 - e)),
    stop("Unknown estimand")
  )
  stopifnot(all(is.finite(raw)), all(raw > 0))
  raw / ave(raw, Z, FUN = mean)
}

#' Evaluate target potential survival
#' @param t Nonnegative numeric times, in simulation time units.
#' @param tau Numeric log marginal hazard ratio.
#' @param z Integer potential arm zero or one.
#' @return Numeric survival probabilities F_z(t).
target_survival <- function(t, tau, z) {
  exp(-exp(tau * z) * t^WEIB_SHAPE)
}

#' Invert target potential survival
#' @param u Numeric survival probabilities in (0, 1].
#' @param tau Numeric log marginal hazard ratio.
#' @param z Integer potential arm zero or one.
#' @return Numeric potential event times in simulation time units.
inverse_target_survival <- function(u, tau, z) {
  (-log(u) * exp(-tau * z))^(1 / WEIB_SHAPE)
}

#' Determine administrative follow-up from control survival
#' @param gamma Numeric control survival probability in (0, 1).
#' @return Numeric end of follow-up t_dag in simulation time units.
followup_end_from_survival <- function(gamma) {
  stopifnot(gamma > 0, gamma < 1)
  (-log(gamma))^(1 / WEIB_SHAPE)
}

#' Calibrate the censoring hazard to follow-up losses
#' @param p_lost Numeric loss probability in [0, 1), excluding administration.
#' @param tau Numeric log marginal hazard ratio.
#' @param z Integer potential arm zero or one.
#' @param t_dag Positive numeric administrative end in simulation time units.
#' @return Numeric exponential censoring rate lambda_z per simulation time unit.
censoring_hazard_from_loss <- function(p_lost, tau, z, t_dag) {
  stopifnot(p_lost >= 0, p_lost < 1, t_dag > 0)
  if (p_lost == 0) return(0)
  f <- function(lambda) {
    integrate(function(t) lambda * exp(-lambda * t) *
                target_survival(t, tau, z), 0, t_dag,
              rel.tol = 1e-10)$value - p_lost
  }
  uniroot(f, c(1e-8, 50), tol = 1e-10)$root
}

#' Evaluate a weighted empirical midpoint distribution
#' @param x Numeric score vector.
#' @param h Positive numeric target weights of matching length.
#' @return Numeric K values in (0, 1), in original row order.
weighted_ecdf_midpoint <- function(x, h) {
  stopifnot(length(x) == length(h), all(h > 0), all(is.finite(x)))
  o <- order(x)
  ans <- numeric(length(x))
  ans[o] <- (cumsum(h[o]) - h[o] / 2) / sum(h)
  ans
}

#' Calculate treated shares in weighted risk sets
#' @param time Numeric observed times.
#' @param Z Integer binary treatment vector.
#' @param w Numeric positive balancing weights.
#' @param tau Numeric log hazard ratio.
#' @param t_eval Numeric evaluation times in the same units as time.
#' @return Numeric pi(t) in evaluation order; NaN for an empty risk set.
treated_share_in_risk_set <- function(time, Z, w, tau, t_eval) {
  o <- order(time)
  v <- w[o] * exp(tau * Z[o])
  s0 <- c(rev(cumsum(rev(v))), 0)
  s1 <- c(rev(cumsum(rev(v * Z[o]))), 0)
  idx <- findInterval(t_eval, time[o], left.open = TRUE) + 1L
  s1[idx] / s0[idx]
}

#' Compute weighted Cox variance approximation diagnostics
#' @param time Numeric observed times.
#' @param delta Integer event indicators.
#' @param Z Integer binary treatment vector.
#' @param w Numeric arm-normalized balancing weights.
#' @param tau Numeric marginal log hazard ratio.
#' @param V Numeric per-unit robust variance.
#' @param components Numeric treated and control terms kappa_z / (r_z * d_z).
#' @return List with arm-specific and pooled Delta, V_tilde and eps diagnostics.
cox_variance_approximation <- function(time, delta, Z, w, tau, V, components) {
  ev <- which(delta == 1)
  pi_ev <- treated_share_in_risk_set(time, Z, w, tau, time[ev])
  deltas <- numeric(2)
  for (z in 0:1) {
    hit <- Z[ev] == z
    event_weights <- w[ev][hit]
    mu <- weighted.mean(pi_ev[hit], event_weights)
    v <- weighted.mean((pi_ev[hit] - mu)^2, event_weights)
    deltas[z + 1] <- v / if (z == 1) (1 - mu)^2 else mu^2
  }
  V_tilde <- sum(components)
  Delta <- sum(components * rev(deltas)) / V_tilde
  eps <- V - V_tilde * (1 + Delta)
  list(Delta1 = deltas[2], Delta0 = deltas[1], Delta = Delta,
       V_tilde = V_tilde, eps = eps, eps_rel = eps / V,
       eps_ratio = abs(eps) / (V - eps))
}

#' Select the Cox tie method for a study
#' @param study Character study identifier.
#' @return Character Cox tie method.
cox_tie_method <- function(study) {
  if (study == "rhc") "efron" else "breslow"
}

#' Fit a robust weighted marginal Cox model
#' @param time Numeric observed times in any consistent time unit.
#' @param delta Integer binary event indicators.
#' @param Z Integer binary treatment vector.
#' @param w Numeric positive balancing weights.
#' @param ties Character Cox tie method.
#' @return Numeric tau_hat, robust se, integer fail and warn flags.
fit_weighted_cox <- function(time, delta, Z, w, ties = "breslow") {
  warn <- 0L
  ans <- tryCatch(withCallingHandlers({
    fit <- survival::coxph(survival::Surv(time, delta) ~ Z,
                          weights = w, robust = TRUE, ties = ties)
    c(tau_hat = unname(coef(fit)[1]), se = sqrt(unname(vcov(fit)[1, 1])))
  }, warning = function(e) {
    warn <<- 1L
    invokeRestart("muffleWarning")
  }), error = function(e) c(tau_hat = NA_real_, se = NA_real_))
  fail <- as.integer(any(!is.finite(ans)))
  if (fail) ans[] <- NA_real_
  c(ans, fail = fail, warn = warn)
}

#' Save an R object atomically
#' @param obj Any serializable R object.
#' @param file Character destination path.
#' @return Invisible file path.
#' @section Files read/written:
#' Writes cache RDS with its caller's documented object structure.
save_rds_atomic <- function(obj, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, paste0(file, ".tmp"))
  if (!file.rename(paste0(file, ".tmp"), file)) stop("RDS rename failed")
  invisible(file)
}

#' Write a CSV table atomically
#' @param df Data frame matching the destination SCHEMA_* constant.
#' @param file Character destination CSV path.
#' @return Invisible file path.
#' @section Files read/written:
#' Writes file with columns defined by its caller's SCHEMA_* constant.
write_csv_atomic <- function(df, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  write.csv(df, paste0(file, ".tmp"), row.names = FALSE)
  if (!file.rename(paste0(file, ".tmp"), file)) stop("CSV rename failed")
  invisible(file)
}

#' Read a typed CSV or construct an empty table
#' @param file Character CSV path.
#' @param schema Named character column classes from a SCHEMA_* constant.
#' @return Data frame with exactly the schema columns and types.
#' @section Files read/written:
#' Reads file; schema specifies every column and its type.
read_csv_if_exists <- function(file, schema) {
  if (file.exists(file)) {
    out <- read.csv(file, colClasses = schema, check.names = FALSE)
    if (!identical(names(out), names(schema))) {
      stop("CSV schema mismatch: ", file)
    }
    return(out)
  }
  as.data.frame(lapply(schema, function(type) vector(type, 0)),
                stringsAsFactors = FALSE)
}

#' Insert or update keyed CSV rows
#' @param rows Data frame with key columns and a subset of schema columns.
#' @param file Character destination CSV path.
#' @param key Character vector of key column names.
#' @param schema Named character column classes from a SCHEMA_* constant.
#' @return Invisible file path.
#' @section Files read/written:
#' Reads and writes file; schema defines every persisted column.
upsert_csv_rows <- function(rows, file, key, schema) {
  stopifnot(all(names(rows) %in% names(schema)), all(key %in% names(rows)))
  old <- read_csv_if_exists(file, schema)
  if (!nrow(rows)) return(invisible(file))
  old_key <- row_keys(old, key)
  new_key <- row_keys(rows, key)
  stopifnot(!anyDuplicated(new_key), !anyDuplicated(old_key))
  idx <- match(new_key, old_key)
  fresh <- is.na(idx)
  if (any(fresh)) {
    add <- as.data.frame(lapply(schema, function(type) {
      rep(switch(type, character = NA_character_, integer = NA_integer_,
                 numeric = NA_real_), sum(fresh))
    }), stringsAsFactors = FALSE)
    old <- rbind(old, add)
    idx[fresh] <- nrow(old) - sum(fresh) + seq_len(sum(fresh))
  }
  for (nm in names(rows)) old[idx, nm] <- rows[[nm]]
  old <- old[do.call(order, old[key]), names(schema), drop = FALSE]
  write_csv_atomic(old, file)
}

#' Encode table keys without numeric joins
#' @param df Data frame containing key columns.
#' @param key Character key column names.
#' @return Character keys; numeric components use CSV output precision.
row_keys <- function(df, key) {
  if (!nrow(df)) return(character())
  parts <- lapply(df[key], function(x) {
    if (is.numeric(x)) sprintf("%.15g", x) else as.character(x)
  })
  do.call(paste, c(parts, sep = "\r"))
}

#' Clear selected columns of keyed CSV rows
#' @param file Character CSV path.
#' @param keys Data frame containing identifying key columns.
#' @param columns Character names of columns to clear.
#' @param schema Named character column classes from a SCHEMA_* constant.
#' @return Invisible file path.
#' @section Files read/written:
#' Reads and writes file with columns specified by schema.
clear_csv_columns <- function(file, keys, columns, schema) {
  df <- read_csv_if_exists(file, schema)
  hit <- row_keys(df, names(keys)) %in% row_keys(keys, names(keys))
  df[hit, columns] <- NA
  write_csv_atomic(df, file)
}

#' Locate a run's replicate cache
#' @param run_id Character run identifier.
#' @param study Character rct, obs, colon or rhc.
#' @return Character cache RDS path, relative to the study root.
replicate_cache_path <- function(run_id, study) {
  stopifnot(length(study) == 1, study %in% c("rct", "obs", "colon", "rhc"))
  file.path("cache", "replicates", study, paste0(run_id, ".rds"))
}

#' Locate the propensity calibration table
#' @return Character CSV path, relative to new_simu; SCHEMA_PS_MODELS.
ps_models_path <- function() file.path("results", "obs", "ps_models.csv")

#' Locate the shared base draws
#' @return Character path to the link-free base-draws RDS.
base_draws_path <- function() file.path("cache", "base_draws.rds")

#' Locate the benchmark checkpoint
#' @return Character path to the benchmark RDS.
benchmark_path <- function() file.path("cache", "benchmark.rds")

#' Locate a synthetic study's calibration diagnostics
#' @param study Character rct or obs.
#' @return Character CSV path for SCHEMA_CHECKS.
checks_path <- function(study) file.path("results", study, "checks.csv")

#' Validate and format a propensity link
#' @param ps_link Character scalar logit, ao, or aorev (reflected AO).
#' @param ps_lambda Positive finite AO shape, one for logit.
#' @return Character link tag logit, ao or aorev with two decimal places.
ps_link_tag <- function(ps_link = "logit", ps_lambda = 1) {
  stopifnot(length(ps_link) == 1, ps_link %in% c("logit", "ao", "aorev"),
            is.numeric(ps_lambda), length(ps_lambda) == 1,
            is.finite(ps_lambda), ps_lambda > 0,
            ps_link != "logit" || ps_lambda == 1)
  if (ps_link == "logit") "logit" else sprintf("%s%.2f", ps_link, ps_lambda)
}

#' Construct the propensity calibration identifier
#' @param r Numeric design treated proportion.
#' @param phi Numeric design overlap.
#' @param ps_link Character scalar logit, ao or aorev.
#' @param ps_lambda Positive finite AO shape, one for logit.
#' @return Character identifier keyed by link, treated proportion and overlap.
make_ps_id <- function(r, phi, ps_link, ps_lambda) {
  sprintf("%s_r%.3f_phi%.2f", ps_link_tag(ps_link, ps_lambda), r, phi)
}

#' Map a treatment linear predictor to a propensity score
#' @param u Numeric vector of linear predictors.
#' @param ps_link Character scalar logit, ao, or aorev (reflected AO).
#' @param ps_lambda Positive finite AO shape, one for logit.
#' @return Numeric propensity vector, in original order.
ps_link_inverse <- function(u, ps_link = "logit", ps_lambda = 1) {
  tag <- ps_link_tag(ps_link, ps_lambda)
  if (ps_lambda == 1) return(plogis(u))
  if (ps_link == "aorev") {
    v <- log(ps_lambda) - u
    log_term <- numeric(length(v))
    k <- v <= 0
    log_term[k] <- log1p(exp(v[k]))
    log_term[!k] <- v[!k] + log1p(exp(-v[!k]))
    e <- exp(-log_term / ps_lambda)
    if (!all(e > 0 & e < 1)) {
      stop("Propensity outside (0, 1) for ", tag, ": predictor range [",
           paste(range(u), collapse = ", "), "]")
    }
    return(e)
  }
  nonpositive <- u <= 0
  log_term <- numeric(length(u))
  log_term[nonpositive] <- log1p(ps_lambda * exp(u[nonpositive]))
  positive <- u[!nonpositive]
  log_term[!nonpositive] <- positive + log(ps_lambda) +
    log1p(exp(-positive) / ps_lambda)
  e <- -expm1(-log_term / ps_lambda)
  if (!all(e > 0 & e < 1)) {
    stop("Propensity outside (0, 1) for ", tag, " (lambda = ", ps_lambda,
         "), predictor range [", paste(range(u), collapse = ", "), "]")
  }
  e
}

#' Map a propensity score to its linear predictor
#' @param e Numeric vector strictly between zero and one.
#' @param ps_link Character scalar logit, ao, or aorev (reflected AO).
#' @param ps_lambda Positive finite AO shape, one for logit.
#' @return Numeric linear predictors in original order.
ps_link_linpred <- function(e, ps_link = "logit", ps_lambda = 1) {
  ps_link_tag(ps_link, ps_lambda)
  stopifnot(all(e > 0 & e < 1))
  if (ps_lambda == 1) return(qlogis(e))
  if (ps_link == "aorev") {
    t <- -ps_lambda * log(e)
    return(log(ps_lambda) - t - log(-expm1(-t)))
  }
  log(expm1(-ps_lambda * log1p(-e))) - log(ps_lambda)
}

#' Calculate the proposed per-unit asymptotic variance
#' @param r Numeric design treated proportion in (0, 1).
#' @param d1 Numeric standardized treated event probability in (0, 1].
#' @param d0 Numeric standardized control event probability in (0, 1].
#' @param kappa Numeric vector of treated and control design effects.
#' @return Numeric variance coefficient V, so estimator variance is V/N.
var_proposed <- function(r, d1, d0, kappa = c(1, 1)) {
  unname(kappa[1] / (r * d1) + kappa[2] / ((1 - r) * d0))
}

#' Calculate the Schoenfeld per-unit variance
#' @param r Numeric design treated proportion in (0, 1).
#' @param d1 Numeric standardized treated event probability.
#' @param d0 Numeric standardized control event probability.
#' @return Numeric variance coefficient V.
var_schoenfeld <- function(r, d1, d0) {
  1 / (r * (1 - r) * (r * d1 + (1 - r) * d0))
}

# All observational methods use the same fitted treatment model and Cox effect.
obs_methods <- function(estimand) {
  stopifnot(estimand %in% c("ATE", "ATT", "ATO"))
  c("prop", if (estimand == "ATE") "hl", "kish")
}

kish_vif <- function(w, Z) {
  one <- Z == 1
  n1 <- as.double(sum(one))
  n0 <- length(Z) - n1
  stopifnot(length(w) == length(Z), n1 > 0, n0 > 0, all(Z %in% 0:1),
            all(is.finite(w)), all(w > 0))
  ratio <- function(x) sum(x^2) / sum(x)^2
  n1 * n0 / length(Z) * (ratio(w[one]) + ratio(w[!one]))
}

# model.matrix() supplies the intercept and expands categorical covariates.
# The logistic fit is shared across estimands with identical covariates and Z.
reference_ps <- function(model, Z) {
  e <- unname(fitted(model))
  X <- model.matrix(model)
  stopifnot(isTRUE(model$converged), nrow(X) == length(Z),
            sum(colnames(X) == "(Intercept)") == 1L,
            all(model$y == Z), all(Z %in% 0:1), length(unique(Z)) == 2L,
            length(e) == length(Z), all(is.finite(e)), all(e > 0 & e < 1))
  r <- mean(Z)
  phi <- overlap_from_ps(e, r)
  ab <- beta_from_overlap(r, phi)
  ols <- lm.fit(X, Z)
  R2 <- 1 - sum(ols$residuals^2) / sum((Z - r)^2)
  stopifnot(is.finite(R2), R2 >= -1e-12, R2 < 1)
  weights <- lapply(c(ATE = "ATE", ATT = "ATT", ATO = "ATO"),
                    function(est) balancing_weights(e, Z, est))
  list(Z = Z, r = r, phi = phi, a = ab$a, b = ab$b, R2 = R2,
       weights = weights, kish = vapply(weights, kish_vif, numeric(1), Z = Z))
}

# Only observed columns cross this boundary. No PS or outcome truth is accepted.
synthetic_reference <- function(data) {
  observed <- data[all.vars(PS_FORMULA_SYN)]
  fit <- glm(PS_FORMULA_SYN, data = observed, family = binomial(),
             na.action = na.fail)
  ref <- reference_ps(fit, observed$Z)
  ref$observed <- observed
  ref
}

event_rates <- function(delta, Z, w) {
  one <- Z == 1
  stopifnot(length(delta) == length(Z), length(w) == length(Z),
            all(delta %in% 0:1))
  c(d1 = weighted.mean(delta[one], w[one]),
    d0 = weighted.mean(delta[!one], w[!one]))
}

# d_z uses study-population standardization for both Schoenfeld comparators.
# d_z^w uses the estimand's weights.
# Planning effect: synthetic studies plan for the superpopulation's true
# marginal log HR (tau_M), passed in as `tau`. The effect to detect is a design
# choice, not a variance input, and the same tau_M defines coverage and bias.
# Only the variance inputs above are estimated from the reference cohort. RHC
# has no true effect, so it plans for the cohort's weighted Cox estimate, which
# is also its coverage reference.
observed_plan <- function(ref, time, delta, estimand, study = "obs",
                          base_rates = event_rates(delta, ref$Z, ref$weights$ATE),
                          tau = NULL) {
  stopifnot(study %in% c("obs", "rhc"), length(time) == length(ref$Z),
            all(is.finite(time)), all(time >= 0))
  methods <- obs_methods(estimand)
  w <- ref$weights[[estimand]]
  rates <- if (estimand == "ATE") base_rates else event_rates(delta, ref$Z, w)
  fit <- NULL
  if (study == "obs") {
    if (length(tau) != 1L || !is.finite(tau) || tau >= 0)
      stop("Synthetic planning needs the negative true effect tau_M for ", estimand)
  } else {
    stopifnot(is.null(tau))
    fit <- fit_weighted_cox(time, delta, ref$Z, w, ties = cox_tie_method(study))
    tau <- unname(fit["tau_hat"])
    if (fit["fail"] != 0 || !is.finite(tau) || tau <= 0)
      stop("Invalid planning Cox effect for ", study, " ", estimand)
    if (fit["warn"] != 0) warning("Planning Cox warning for ", study, " ", estimand)
  }
  tau <- unname(tau)
  r <- ref$r
  k <- design_effect_beta(ref$a, ref$b, estimand)
  inputs <- data.frame(
    r_plan = r, phi_plan = ref$phi, a_plan = ref$a, b_plan = ref$b,
    d1_plan = rates[[1]], d0_plan = rates[[2]],
    d1_base = base_rates[[1]], d0_base = base_rates[[2]], tau_plan = tau,
    kappa1_plan = k[[1]], kappa0_plan = k[[2]],
    R2_ZX = if ("hl" %in% methods) ref$R2 else NA_real_,
    vif_kish = ref$kish[[estimand]]
  )
  list(plan = obs_variances(inputs, estimand), fit = fit)
}

# Recompute all derived fields together, including for the descriptive RHC check.
obs_variances <- function(inputs, estimand) {
  x <- inputs[OBS_INPUTS]
  r <- x$r_plan
  rates <- c(x$d1_plan, x$d0_plan, x$d1_base, x$d0_base)
  stopifnot(nrow(x) == 1L, r > 0, r < 1, all(is.finite(rates)),
            all(rates > 0 & rates <= 1), is.finite(x$tau_plan), x$tau_plan != 0,
            is.finite(x$vif_kish), x$vif_kish >= 1 - 1e-10)
  x$d_plan <- r * x$d1_plan + (1 - r) * x$d0_plan
  x$d_base <- r * x$d1_base + (1 - r) * x$d0_base
  x$V_S_plan <- var_schoenfeld(r, x$d1_base, x$d0_base)
  x$V_prop <- var_proposed(r, x$d1_plan, x$d0_plan,
                           c(x$kappa1_plan, x$kappa0_plan))
  x$vif_hl <- x$V_hl <- NA_real_
  if (estimand == "ATE") {
    stopifnot(x$R2_ZX >= -1e-12, x$R2_ZX < 1,
              x$d1_plan == x$d1_base, x$d0_plan == x$d0_base)
    x$vif_hl <- 1 / (1 - x$R2_ZX)
    x$V_hl <- x$V_S_plan * x$vif_hl
  }
  x$V_kish <- x$V_S_plan * x$vif_kish
  V <- unlist(x[paste0("V_", obs_methods(estimand))])
  stopifnot(all(is.finite(V)), all(V > 0))
  x[OBS_PLAN]
}

obs_sample_sizes <- function(plan, estimand) {
  ids <- obs_methods(estimand)
  V <- unname(unlist(plan[paste0("V_", ids)]))
  ns <- sample_size_from_var(V, plan$tau_plan)
  stopifnot(length(ns) == length(ids), all(is.finite(ns)), all(ns >= 2))
  setNames(ns, paste0("N_", ids))
}

#' Calculate required sample size from variance
#' @param V Numeric per-unit variance coefficient, possibly Inf.
#' @param tau Nonzero numeric design log hazard ratio.
#' @return Numeric integer-valued sample size N, possibly Inf.
sample_size_from_var <- function(V, tau) ceiling(ZBAR^2 * V / tau^2)

#' Calculate the Freedman sample size
#' @param r Numeric design treated proportion in (0, 1).
#' @param tau Nonzero numeric design log hazard ratio.
#' @param F0_tdag Numeric control potential survival at administrative end.
#' @param p_lost Numeric pooled loss probability, excluding administration.
#' @return Numeric integer-valued total sample size N.
sample_size_freedman <- function(r, tau, F0_tdag, p_lost) {
  theta <- exp(tau)
  D <- ZBAR^2 * (1 - r + r * theta)^2 / (r * (1 - r) * (1 - theta)^2)
  d_F <- r * (1 - F0_tdag^theta) + (1 - r) * (1 - F0_tdag)
  ceiling(D / (d_F * (1 - p_lost)))
}

#' Calculate one-sided asymptotic power
#' @param N Positive numeric sample size.
#' @param tau Numeric design log hazard ratio.
#' @param V Positive numeric per-unit variance coefficient.
#' @return Numeric rejection probability in the direction of tau.
asymptotic_power <- function(N, tau, V) {
  pnorm(sqrt(N * tau^2 / V) - Z_ALPHA)
}

# Randomized study calculations are unchanged.
planned_sample_sizes <- function(design, estimand, inputs) {
  x <- inputs
  stopifnot(x$tau != 0, design == "rct", estimand == "RCT")
  k <- design_effect_beta(x$a, x$b, estimand)
  out <- c(N_prop = sample_size_from_var(
    var_proposed(x$r, x$d1, x$d0, k), x$tau
  ))
  c(out, N_schoen = sample_size_from_var(
    var_schoenfeld(x$r, x$d1, x$d0), x$tau
  ), N_freed = sample_size_freedman(
    x$r, x$tau, x$F0_tdag, x$p_lost
  ))
}

# A redirected work directory must never expose the previous project's caches.
simulation_work_dir <- function(root) {
  work <- normalizePath(Sys.getenv("SIM_WORK_DIR", root), mustWork = TRUE)
  legacy <- file.path(dirname(root), "new_simu")
  if (tolower(work) == tolower(legacy) ||
      startsWith(tolower(work), paste0(tolower(legacy), "/")))
    stop("SIM_WORK_DIR points into the original simulation")
  work
}
