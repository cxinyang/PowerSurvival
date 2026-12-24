# Layer 2: common draws, calibration, superpopulations and truth diagnostics.

#' Generate common synthetic superpopulation draws
#' @param M Positive integer superpopulation size.
#' @param seed Integer seed, normally MASTER_SEED.
#' @return List X (M by 6), Xe, Xperp, U_Z, U_C, xi0, xi1, seed, RNGkind.
#' @section Files read/written:
#' Writes base_draws_path() with the returned list.
generate_base_draws <- function(M, seed) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(seed)
  Sigma <- diag(c(rep(1, 3), rep(0.25, 3)))
  Sigma[1:3, 1:3] <- 0.5
  diag(Sigma)[1:3] <- 1
  X <- cbind(matrix(rnorm(M * 3), M, 3) %*% chol(Sigma[1:3, 1:3]),
             matrix(rbinom(M * 3, 1, 0.5), M, 3))
  colnames(X) <- paste0("X", 1:6)
  bt <- BETA_PS / sqrt(drop(t(BETA_PS) %*% Sigma %*% BETA_PS))
  tp <- THETA_OUT - drop(t(THETA_OUT) %*% Sigma %*% bt) * bt
  tp <- tp / sqrt(drop(t(tp) %*% Sigma %*% tp))
  centered <- sweep(X, 2, c(0, 0, 0, 0.5, 0.5, 0.5))
  base <- list(
    X = X, Xe = drop(centered %*% bt), Xperp = drop(centered %*% tp),
    U_Z = runif(M), U_C = runif(M), xi0 = rnorm(M), xi1 = rnorm(M),
    seed = seed, RNGkind = RNGkind()
  )
  save_rds_atomic(base, base_draws_path())
  base
}

#' Calibrate and persist a propensity model
#' @param base List of common base draws with numeric Xe vector.
#' @param r Numeric design treated proportion in (0, 1).
#' @param phi Numeric overlap in (0, 1]; one denotes RCT.
#' @param ps_link Character scalar logit, ao or aorev.
#' @param ps_lambda Positive finite AO shape, one for logit.
#' @return List omega0 and omega1 (intercept and slope), ps_id (calibration
#'   identifier or NA for RCT), ps_link and ps_lambda (link metadata).
#' @section Files read/written:
#' Reads and upserts results/obs/ps_models.csv using SCHEMA_PS_MODELS.
tune_ps_model <- function(base, r, phi, ps_link, ps_lambda) {
  if (phi == 1) {
    return(list(omega0 = ps_link_linpred(r, ps_link, ps_lambda), omega1 = 0,
                ps_id = NA_character_, ps_link = ps_link,
                ps_lambda = ps_lambda))
  }
  ps_id <- make_ps_id(r, phi, ps_link, ps_lambda)
  saved <- read_csv_if_exists(ps_models_path(), SCHEMA_PS_MODELS)
  hit <- match(ps_id, saved$ps_id)
  inverse <- function(u) ps_link_inverse(u, ps_link, ps_lambda)
  upper <- if (ps_link == "aorev" && ps_lambda == 5) 4 else 10
  if (is.na(hit)) {
    intercept <- function(slope) {
      uniroot(function(x) mean(inverse(x + slope * base$Xe)) - r,
              c(-10, 10), tol = 1e-10)$root
    }
    f <- function(slope) {
      e <- inverse(intercept(slope) + slope * base$Xe)
      overlap_from_ps(e, r) - phi
    }
    omega1 <- uniroot(f, c(0, upper), tol = 1e-10)$root
    omega0 <- intercept(omega1)
    stopifnot(abs(f(omega1)) < 1e-8, omega1 > 0)
    # Compute the diagnostic at the precision write.csv will persist.
    omega0 <- as.numeric(sprintf("%.15g", omega0))
    omega1 <- as.numeric(sprintf("%.15g", omega1))
    phi_check <- overlap_from_ps(inverse(omega0 + omega1 * base$Xe), r)
    stopifnot(abs(phi_check - phi) < 1e-8)
    row <- data.frame(
      ps_id = ps_id, ps_link = ps_link, ps_lambda = ps_lambda,
      r = r, phi = phi, omega0 = omega0, omega1 = omega1,
      phi_check = phi_check
    )
    upsert_csv_rows(row, ps_models_path(), "ps_id", SCHEMA_PS_MODELS)
    saved <- read_csv_if_exists(ps_models_path(), SCHEMA_PS_MODELS)
    hit <- match(ps_id, saved$ps_id)
  }
  x <- saved[hit, ]
  stopifnot(x$ps_link == ps_link, x$ps_lambda == ps_lambda,
            abs(x$r - r) < 1e-12, abs(x$phi - phi) < 1e-12,
            is.finite(x$omega0), x$omega1 > 0, x$omega1 < upper,
            abs(x$phi_check - phi) < 1e-8)
  e <- inverse(x$omega0 + x$omega1 * base$Xe)
  stopifnot(abs(mean(e) - r) < 1e-8, abs(overlap_from_ps(e, r) - phi) < 1e-8)
  as.list(saved[hit, c("omega0", "omega1", "ps_id", "ps_link", "ps_lambda")])
}

#' Build a target marginal proportional hazards superpopulation
#' @param base Common base draws from generate_base_draws.
#' @param setting List design, scenario, estimand, r, phi, hr, gamma, p0,
#'   p1, R2, rho, ps_link, ps_lambda, sp_id; probabilities unitless.
#' @param ps Coefficients and link metadata from tune_ps_model.
#' @return List df (X1..X6, e, Z, zeta, T0, T1, C, time, delta, lost),
#'   par (tau0, t_dag, lambda0, lambda1, omega0, omega1, ps_id, ps_link,
#'   ps_lambda); times in simulation units.
build_superpop <- function(base, setting, ps) {
  s <- setting
  stopifnot(identical(ps$ps_link, s$ps_link), ps$ps_lambda == s$ps_lambda)
  stopifnot(s$R2 >= 0, s$R2 <= 1, abs(s$rho) <= 1)
  e <- ps_link_inverse(ps$omega0 + ps$omega1 * base$Xe, s$ps_link, s$ps_lambda)
  Z <- as.integer(base$U_Z < e)
  h <- tilting_function(e, s$estimand)
  Xy <- s$rho * base$Xe + sqrt(1 - s$rho^2) * base$Xperp
  zeta0 <- sqrt(s$R2) * Xy + sqrt(1 - s$R2) * base$xi0
  zeta1 <- sqrt(s$R2) * Xy + sqrt(1 - s$R2) * base$xi1
  tau0 <- log(s$hr)
  T0 <- inverse_target_survival(weighted_ecdf_midpoint(zeta0, h), tau0, 0)
  T1 <- inverse_target_survival(weighted_ecdf_midpoint(zeta1, h), tau0, 1)
  t_dag <- followup_end_from_survival(s$gamma)
  lambda0 <- censoring_hazard_from_loss(s$p0, tau0, 0, t_dag)
  lambda1 <- censoring_hazard_from_loss(s$p1, tau0, 1, t_dag)
  lambda <- ifelse(Z == 1, lambda1, lambda0)
  C <- ifelse(lambda == 0, Inf, -log(base$U_C) / lambda)
  Tstar <- ifelse(Z == 1, T1, T0)
  df <- data.frame(
    base$X, e = e, Z = Z, zeta = ifelse(Z == 1, zeta1, zeta0),
    T0 = T0, T1 = T1, C = C, time = pmin(Tstar, C, t_dag),
    delta = as.integer(Tstar <= pmin(C, t_dag)),
    lost = as.integer(C < pmin(Tstar, t_dag))
  )
  list(df = df, par = c(list(tau0 = tau0, t_dag = t_dag,
                            lambda0 = lambda0, lambda1 = lambda1), ps))
}

#' Compute risk-set approximation terms and bounds
#' @param superpop List df and par returned by build_superpop.
#' @param setting Superpopulation setting list, including gamma and estimand.
#' @param w Numeric arm-normalized true balancing weights.
#' @param h Numeric target tilting weights over all units.
#' @param tau_M Numeric superpopulation marginal log hazard ratio.
#' @param V_PM Numeric superpopulation per-unit robust variance.
#' @param r_real Numeric realized treated proportion.
#' @param d1 Numeric standardized treated event probability.
#' @param d0 Numeric standardized control event probability.
#' @param kappa_true Numeric treated and control empirical design effects.
#' @param a Numeric design Beta shape, NA for RCT.
#' @param b Numeric design Beta shape, NA for RCT.
#' @return List pi_l, pi_u, Delta1, Delta0, Delta, eps, eps_rel,
#'   eps_ratio, bound_Delta, bound_eps_beta, bound_eps_true,
#'   sigma1_true, sigma0_true; all unitless except variance residual eps.
compute_approximation_terms <- function(superpop, setting, w, h, tau_M,
                                        V_PM, r_real, d1, d0, kappa_true,
                                        a, b) {
  df <- superpop$df
  grid <- seq(0, superpop$par$t_dag, length.out = 1000)
  pi_grid <- treated_share_in_risk_set(df$time, df$Z, w, tau_M, grid)
  pi_l <- min(pi_grid)
  pi_u <- max(pi_grid)
  components <- kappa_true / c(r_real * d1, (1 - r_real) * d0)
  terms <- cox_variance_approximation(
    df$time, df$delta, df$Z, w, tau_M, V_PM, components
  )
  bound_Delta <- (pi_u - pi_l)^2 / (4 * terms$V_tilde) * sum(
    components / c((1 - pi_u) * (1 - pi_l), pi_u * pi_l)
  )
  sigma_true <- numeric(2)
  for (z in 0:1) {
    wz <- h / if (z == 1) df$e else (1 - df$e)
    mu <- weighted.mean(wz, h)
    sigma_true[2 - z] <- sqrt(weighted.mean((wz - mu)^2, h)) / mu
  }
  M <- pmax(1, -exp(tau_M * c(1, 0)) * log(setting$gamma))
  L <- c(((1 - pi_u) / (1 - pi_l))^2 * d1, (pi_l / pi_u)^2 * d0)
  multiplier <- sqrt(pmax(0, M^2 / L - 1))
  sigma_beta <- weight_cv_beta(a, b, setting$estimand)
  terms$V_tilde <- NULL
  c(
    list(pi_l = pi_l, pi_u = pi_u), terms,
    list(bound_Delta = bound_Delta,
         bound_eps_beta = max(sigma_beta * multiplier),
         bound_eps_true = max(sigma_true * multiplier),
         sigma1_true = sigma_true[1], sigma0_true = sigma_true[2])
  )
}

#' Compute superpopulation truth and formula diagnostics
#' @param superpop List df and par returned by build_superpop.
#' @param setting List of SCHEMA_SUPERPOPS setting fields.
#' @return One-row data frame: settings and TRUTH_COLUMNS in SCHEMA_SUPERPOPS,
#'   including design/realized overlap, event/loss rates, tau_M, V_PM and
#' bounds.
compute_superpop_truth <- function(superpop, setting) {
  s <- setting
  df <- superpop$df
  M <- nrow(df)
  h <- tilting_function(df$e, s$estimand)
  w <- balancing_weights(df$e, df$Z, s$estimand)
  ab <- if (s$design == "rct") list(a = NA_real_, b = NA_real_) else {
    beta_from_overlap(s$r, s$phi)
  }
  kb <- design_effect_beta(ab$a, ab$b, s$estimand)
  kt <- c(1 + var(w[df$Z == 1]), 1 + var(w[df$Z == 0]))
  d1 <- weighted.mean(df$delta[df$Z == 1], w[df$Z == 1])
  d0 <- weighted.mean(df$delta[df$Z == 0], w[df$Z == 0])
  p1 <- weighted.mean(df$lost[df$Z == 1], w[df$Z == 1])
  p0 <- weighted.mean(df$lost[df$Z == 0], w[df$Z == 0])
  fit <- fit_weighted_cox(df$time, df$delta, df$Z, w)
  if (fit["fail"] == 1) stop("Superpopulation Cox fit failed: ", s$sp_id)
  tau_M <- unname(fit["tau_hat"])
  V_PM <- unname(M * fit["se"]^2)
  r_real <- mean(df$Z)
  terms <- compute_approximation_terms(
    superpop, s, w, h, tau_M, V_PM, r_real, d1, d0, kt, ab$a, ab$b
  )
  z1 <- df$zeta[df$Z == 1]
  z0 <- df$zeta[df$Z == 0]
  truth <- c(s[SETTING_COLUMNS], superpop$par[c(
    "ps_id", "omega0", "omega1", "lambda0", "lambda1", "t_dag"
  )], list(
    r_real = r_real, phi_real = overlap_from_ps(df$e, mean(df$e)),
    a = ab$a, b = ab$b, kappa1_beta = unname(kb[1]),
    kappa0_beta = unname(kb[2]), kappa1_true = kt[1], kappa0_true = kt[2],
    d1 = d1, d0 = d0, dbar1 = mean(df$delta[df$Z == 1]),
    dbar0 = mean(df$delta[df$Z == 0]), d = s$r * d1 + (1 - s$r) * d0,
    p1_real = p1, p0_real = p0, p_real = s$r * p1 + (1 - s$r) * p0,
    F0_tdag_real = weighted.mean(df$T0 >= superpop$par$t_dag, h),
    tau_M = tau_M, V_PM = V_PM,
    ratio_Vt_V = var_proposed(s$r, d1, d0, kb) / V_PM,
    smd_zeta = (mean(z1) - mean(z0)) / sqrt((var(z1) + var(z0)) / 2)
  ), terms)
  as.data.frame(truth, stringsAsFactors = FALSE)[c(
    SETTING_COLUMNS, TRUTH_COLUMNS
  )]
}

#' Validate superpopulation calibration and approximation diagnostics
#' @param truth One-row data frame returned by compute_superpop_truth.
#' @return Invisible TRUE, or stops on failed calibration; warns on diagnostics.
check_superpop_targets <- function(truth) {
  x <- truth
  id <- x$sp_id
  if (!is.finite(x$tau_M) || !is.finite(x$V_PM)) {
    stop("Non-finite superpopulation Cox truth: ", id)
  }
  checks <- c(
    log_hr = abs(x$tau_M - log(x$hr)) < 0.01,
    r = abs(x$r_real - x$r) < 0.005,
    phi = abs(x$phi_real - x$phi) < 0.005,
    p1 = abs(x$p1_real - x$p1) < 0.005,
    p0 = abs(x$p0_real - x$p0) < 0.005
  )
  if (!all(checks)) stop("Calibration failed for ", id, ": ",
                         paste(names(checks)[!checks], collapse = ", "))
  values <- c(Delta = x$Delta, abs_eps_rel = abs(x$eps_rel),
              ratio_Vt_V = x$ratio_Vt_V)
  thresholds <- c(0.02, 0.12, if (x$ratio_Vt_V < 0.95) 0.95 else 1.35)
  flagged <- c(values[1:2] > thresholds[1:2],
               x$ratio_Vt_V < 0.95 || x$ratio_Vt_V > 1.35)
  for (i in which(flagged)) {
    check <- names(values)[i]
    value <- unname(values[i])
    threshold <- thresholds[i]
    condition <- simpleWarning(sprintf(
      "Approximation diagnostic for %s: %s = %.6g (threshold %.6g)",
      id, check, value, threshold
    ))
    condition$check <- check
    condition$value <- value
    condition$threshold <- threshold
    class(condition) <- c("superpop_warning", class(condition))
    warning(condition)
  }
  invisible(TRUE)
}

#' Record superpopulation diagnostics before checkpointing truth
#' @param truth One-row truth data frame with SCHEMA_SUPERPOPS columns.
#' @param study Character rct or obs.
#' @return Invisibly TRUE, or stops on failed calibration.
#' @section Files read/written:
#' Upserts emitted diagnostic warnings into checks_path(study), SCHEMA_CHECKS.
record_superpop_checks <- function(truth, study) {
  withCallingHandlers(check_superpop_targets(truth),
                      superpop_warning = function(warning) {
    row <- truth[c("sp_id", "scenario", "estimand", "r", "phi", "hr")]
    row$check <- warning$check
    row$value <- warning$value
    row$threshold <- warning$threshold
    upsert_csv_rows(row, checks_path(study), c("sp_id", "check"),
                    SCHEMA_CHECKS)
  })
}

# DGP diagnostics only. These scores never enter the observational planner.
write_ps_tails <- function(base, ids) {
  models <- read_csv_if_exists(ps_models_path(), SCHEMA_PS_MODELS)
  models <- models[match(ids, models$ps_id), ]
  stopifnot(!anyNA(models$ps_id), !anyDuplicated(models$ps_id))
  rows <- lapply(seq_len(nrow(models)), function(i) {
    x <- models[i, ]
    e <- ps_link_inverse(x$omega0 + x$omega1 * base$Xe,
                         x$ps_link, x$ps_lambda)
    q <- quantile(e, c(.001, .01, .05, .5, .95, .99, .999), names = FALSE)
    data.frame(x, M = length(e), mean_e = mean(e),
               phi_e = overlap_from_ps(e, x$r), min_e = min(e), max_e = max(e),
               q001 = q[1], q01 = q[2], q05 = q[3], q50 = q[4],
               q95 = q[5], q99 = q[6], q999 = q[7],
               below01 = mean(e < .01), below05 = mean(e < .05),
               below10 = mean(e < .1), above90 = mean(e > .9),
               above95 = mean(e > .95), above99 = mean(e > .99))
  })
  write_csv_atomic(do.call(rbind, rows), "results/obs/ps_tail_diagnostics.csv")
}
