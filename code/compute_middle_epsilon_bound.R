# Recompute Proposition 3's middle bound for the Table 10 superpopulations.
# Uses the original draws and calibration, without refitting or resampling.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
script <- gsub("~+~", " ", script, fixed = TRUE)
code_dir <- dirname(normalizePath(script))
root <- normalizePath(file.path(code_dir, ".."))
source(file.path(code_dir, "R/utils.R"))
source(file.path(code_dir, "R/design.R"))
setwd(simulation_work_dir(root))

# The Gaussian coordinates give a bivariate normal for (Xe, Xperp)
# conditional on each of the eight equally likely Bernoulli patterns.
score_mixture <- function() {
  gaussian <- matrix(0.5, 3, 3)
  diag(gaussian) <- 1
  covariates <- diag(c(rep(1, 3), rep(0.25, 3)))
  covariates[1:3, 1:3] <- gaussian
  beta <- BETA_PS / sqrt(drop(crossprod(BETA_PS, covariates %*% BETA_PS)))
  theta <- THETA_OUT -
    drop(crossprod(THETA_OUT, covariates %*% beta)) * beta
  theta <- theta / sqrt(drop(crossprod(theta, covariates %*% theta)))
  binary <- as.matrix(expand.grid(rep(list(c(-0.5, 0.5)), 3)))
  coefficients <- cbind(beta, theta)
  list(means = binary %*% coefficients[4:6, ],
       covariance = crossprod(coefficients[1:3, ],
                              gaussian %*% coefficients[1:3, ]))
}

trapezoid <- function(x, y) {
  c(0, cumsum(diff(x) * (head(y, -1L) + tail(y, -1L)) / 2))
}

# Given potential event time t, integrate the squared score over independent
# censoring. The last entry is the score for an event after administrative
# follow-up. All other entries represent event times at interval midpoints.
score_integral <- function(s, z, n_grid) {
  u <- seq(0, -log(s$gamma), length.out = 2L * n_grid + 1L)
  time <- u^(1 / WEIB_SHAPE)
  treated <- s$r * s$hr * exp(-s$hr * u - s$lambda1 * time)
  control <- (1 - s$r) * exp(-u - s$lambda0 * time)
  risk_share <- treated / (treated + control)
  hazard_ratio <- s$hr^z
  lambda <- c(s$lambda0, s$lambda1)[z + 1L]
  censor_survival <- exp(-lambda * time)
  integrated_score <- hazard_ratio * trapezoid(u, z - risk_share)
  loss <- trapezoid(time, lambda * censor_survival * integrated_score^2)
  event <- loss + censor_survival * (z - risk_share - integrated_score)^2
  last <- length(u)
  midpoint <- seq.int(2L, last - 1L, by = 2L)
  score <- c(event[midpoint], loss[last] +
               censor_survival[last] * integrated_score[last]^2)
  list(
    first = score[1L], increments = diff(score),
    cutoff_prob = exp(-hazard_ratio * u[midpoint + 1L]),
    mean = tail(trapezoid(u, hazard_ratio * exp(-hazard_ratio * u) *
                            censor_survival * (z - risk_share)^2), 1L)
  )
}

# Since event time decreases with prognosis, a normal prognosis below each
# cutoff contributes the corresponding increment in the integrated score.
expected_score <- function(means, sd, cutoffs, score) {
  probability <- pnorm(outer(means, cutoffs, function(mu, b) b - mu) / sd)
  score$first + drop(probability %*% score$increments)
}

weighted_variance <- function(x, w) {
  weighted.mean((x - weighted.mean(x, w))^2, w)
}

arm_moments <- function(s, z, h, scores, xe, xe_grid, mixture, n_grid) {
  model <- score_integral(s, z, n_grid)
  order <- scores$order[[z + 1L]]
  ordered_h <- h[order]
  probability <- (cumsum(ordered_h) - ordered_h / 2) / sum(h)
  cutoffs <- approx(probability, scores$zeta[[z + 1L]][order],
                    xout = model$cutoff_prob)$y
  mu <- scores$mu
  mu_grid <- seq(min(mu), max(mu), length.out = length(xe_grid))
  q_full <- approx(mu_grid, expected_score(mu_grid, sqrt(1 - s$R2),
                                           cutoffs, model), xout = mu)$y

  cov <- mixture$covariance
  slope <- cov[1, 2] / cov[1, 1]
  cond_var <- cov[2, 2] - slope^2 * cov[1, 1]
  cond_sd <- sqrt(1 - s$R2 + s$R2 * (1 - s$rho^2) * cond_var)
  densities <- matrix(0, nrow = length(xe_grid), ncol = 8L)
  conditional <- densities
  for (j in seq_len(8L)) {
    centered <- xe_grid - mixture$means[j, 1]
    densities[, j] <- dnorm(centered, sd = sqrt(cov[1, 1]))
    perp <- mixture$means[j, 2] + slope * centered
    cond_mu <- sqrt(s$R2) *
      (s$rho * xe_grid + sqrt(1 - s$rho^2) * perp)
    conditional[, j] <- expected_score(cond_mu, cond_sd, cutoffs, model)
  }
  q_ps <- approx(xe_grid, rowSums(densities * conditional) /
                   rowSums(densities), xout = xe)$y
  full_var <- weighted_variance(q_full, h)
  ps_var <- weighted_variance(q_ps, h)
  q_mean <- weighted.mean(q_full, h)
  stopifnot(abs(q_mean / model$mean - 1) < 0.01,
            abs(weighted.mean(q_ps, h) / q_mean - 1) < 0.01,
            ps_var <= full_var)
  c(rho = sqrt(ps_var / full_var), chi = sqrt(full_var) / q_mean)
}

pops <- read_csv_if_exists("results/obs/superpops.csv", SCHEMA_SUPERPOPS)
scenarios <- SCENARIOS_OBS$scenario[c(1, 2, 5, 6)]
pops <- pops[pops$scenario %in% scenarios & pops$hr != 1 &
               round(pops$r, 3) %in% round(R_GRID[1:2], 3), ]
stopifnot(nrow(pops) == length(scenarios) * 2L * length(PHI_GRID) * 3L)
base <- readRDS(base_draws_path())
mixture <- score_mixture()
grid_points <- as.integer(Sys.getenv("SIM_BOUND_GRID", "1000"))
stopifnot(length(grid_points) == 1L, is.finite(grid_points), grid_points >= 100L)
xe <- base$Xe
xe_grid <- seq(min(xe), max(xe), length.out = grid_points + 1L)
settings <- unique(pops[c("R2", "rho")])
score_key <- function(R2, rho) paste(R2, rho)
scores <- list()
for (i in seq_len(nrow(settings))) {
  a <- settings[i, ]
  mu <- sqrt(a$R2) * (a$rho * xe + sqrt(1 - a$rho^2) * base$Xperp)
  zeta <- lapply(list(base$xi0, base$xi1), function(noise) {
    mu + sqrt(1 - a$R2) * noise
  })
  scores[[score_key(a$R2, a$rho)]] <- list(mu = mu, zeta = zeta,
                                         order = lapply(zeta, order))
}
rm(base)

middle_bound <- function(s) {
  h <- tilting_function(ps_link_inverse(s$omega0 + s$omega1 * xe,
                                        s$ps_link, s$ps_lambda), s$estimand)
  latents <- scores[[score_key(s$R2, s$rho)]]
  moments <- vapply(1:0, function(z) {
    arm_moments(s, z, h, latents, xe, xe_grid, mixture, grid_points)
  }, numeric(2))
  sigma <- c(s$sigma1_true, s$sigma0_true)
  # Match the previously saved M and L plug-ins, changing only the rho factor.
  M <- pmax(1, -exp(s$tau_M * 1:0) * log(s$gamma))
  L <- c(((1 - s$pi_u) / (1 - s$pi_l))^2 * s$d1,
         (s$pi_l / s$pi_u)^2 * s$d0)
  conservative <- sigma * sqrt(M^2 / L - 1)
  stopifnot(abs(max(conservative) - s$bound_eps_true) < 1e-10)
  first <- max(sigma * moments[1L, ] * moments[2L, ])
  middle <- max(conservative * moments[1L, ])
  stopifnot(first <= middle, middle <= s$bound_eps_true)
  data.frame(sp_id = s$sp_id, scenario = s$scenario, estimand = s$estimand,
             r = s$r, phi = s$phi, hr = s$hr,
             rho1_Q = moments[1L, 1L], rho0_Q = moments[1L, 2L],
             eps_ratio = s$eps_ratio,
             bound_eps_middle = middle, bound_eps_conservative = s$bound_eps_true)
}

out <- do.call(rbind, lapply(seq_len(nrow(pops)), function(i) {
  middle_bound(pops[i, ])
}))
path <- Sys.getenv("SIM_BOUND_OUTPUT", "results/obs/epsilon_middle_bound.csv")
write_csv_atomic(out, path)
