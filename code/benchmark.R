# Benchmark one million-row Cox fit and B=100 observational replicates.
# Reads the core modules; writes base cache, benchmark cache and timing CSV.

# Establish paths relative to code/ and load the planned dependencies.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
script <- gsub("~+~", " ", script, fixed = TRUE)
code_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
root <- normalizePath(file.path(code_dir, ".."))
.libPaths(c(file.path(root, ".library"), .libPaths()))
source(file.path(code_dir, "R/utils.R"))
source(file.path(code_dir, "R/design.R"))
source(file.path(code_dir, "R/dgp.R"))
source(file.path(code_dir, "R/evaluate.R"))
setwd(simulation_work_dir(root))
n_cores <- as.integer(Sys.getenv("SIM_N_CORES", "16"))
stopifnot(n_cores >= 1)

# Load or create the production common draws.
file <- base_draws_path()
base <- if (file.exists(file)) readRDS(file) else {
  generate_base_draws(M_SUPER, MASTER_SEED)
}
stopifnot(nrow(base$X) == M_SUPER, base$seed == MASTER_SEED,
          identical(base$RNGkind, RNGkind()))
pilot_grid <- build_settings_grid("obs")
centre <- SCENARIOS_OBS[1, ]
s <- as.list(pilot_grid[pilot_grid$scenario == centre$scenario &
                          pilot_grid$hr == centre$hr &
                          pilot_grid$estimand == "ATE" &
                          pilot_grid$r == R_GRID[2] &
                          pilot_grid$phi == PHI_GRID[5], ])
s$scenario <- "benchmark"
s$sp_id <- make_superpop_id(s)
build_time <- system.time({
  ps <- tune_ps_model(base, s$r, s$phi, s$ps_link, s$ps_lambda)
  sp <- build_superpop(base, s, ps)
})[["elapsed"]]

# Time the requested million-row robust Cox model separately from diagnostics.
w <- balancing_weights(sp$df$e, sp$df$Z, s$estimand)
cox_time <- system.time({
  fit <- fit_weighted_cox(sp$df$time, sp$df$delta, sp$df$Z, w)
})[["elapsed"]]
stopifnot(fit["fail"] == 0)
truth_time <- system.time({
  truth <- compute_superpop_truth(sp, s)
  check_superpop_targets(truth)
})[["elapsed"]]
planning_time <- system.time({
  ref <- synthetic_reference(sp$df[all.vars(PS_FORMULA_SYN)])
  plan <- observed_plan(ref, sp$df$time, sp$df$delta, "ATE",
                        tau = truth$tau_M)$plan
  N <- obs_sample_sizes(plan, "ATE")[["N_prop"]]
})[["elapsed"]]
run <- data.frame(
  run_id = make_run_id(s$sp_id, "prop"), sp_id = s$sp_id, study = "obs",
  design = "obs",
  estimand = "ATE", r = s$r, formula = "prop", N = N, B = 100L,
  tau_target = truth$tau_M, tau_sign = -1,
  pair_sp_id = NA_character_
)
# Use a fresh benchmark run to measure actual execution, not a cache lookup.
file <- replicate_cache_path(run$run_id, run$study)
if (file.exists(file)) file.remove(file)
rep_time <- system.time({
  reps <- run_replicates(sp$df, run, PS_FORMULA_SYN, n_cores)
})[["elapsed"]]

# Approximate all observational runs from the fitted pilot. No analytic
# substitutes for the data-dependent VIFs are used for planning or timing.
work <- c(rct = 0, obs = 0)
counts <- c(rct = 0L, obs = 0L)
n_populations <- c(rct = 0L, obs = 0L)
for (design in names(n_populations)) {
  grid <- build_settings_grid(design)
  scenarios <- if (design == "rct") SCENARIOS_RCT else SCENARIOS_OBS
  n_populations[design] <- nrow(grid)
  for (i in which(grid$hr != 1)) {
    x <- as.list(grid[i, ])
    if (design == "obs") {
      n <- length(obs_methods(x$estimand)) +
        as.integer(x$scenario %in% scenarios$scenario[scenarios$null])
      counts[design] <- counts[design] + n
      work[design] <- work[design] + n * N * log(N)
      next
    }
    td <- followup_end_from_survival(x$gamma)
    loss <- c(x$p0, x$p1)
    lam <- vapply(0:1, function(z) {
      censoring_hazard_from_loss(loss[z + 1], log(x$hr), z, td)
    }, numeric(1))
    d <- 1 - target_survival(td, log(x$hr), 0:1) * exp(-lam * td) - loss
    ab <- list(a = NA, b = NA)
    inputs <- c(list(r = x$r, phi = x$phi, tau = log(x$hr), d1 = d[2],
                     d0 = d[1], F0_tdag = x$gamma,
                     p_lost = x$r * x$p1 + (1 - x$r) * x$p0), ab)
    ns <- planned_sample_sizes(design, x$estimand, inputs)
    if (x$scenario %in% scenarios$scenario[scenarios$null] &&
        round(x$hr, 1) %in% HR_REPORTED) {
      ns <- c(ns, ns["N_prop"])
    }
    # RCT fits one Cox model; obs fits two Cox models and a PS model.
    work[design] <- work[design] + 0.4 * sum(ns * log(ns))
    counts[design] <- counts[design] + length(ns)
  }
}
unit_time <- rep_time / 100 / (N * log(N))
projected_reps <- work * B_REP * unit_time
projected_builds <- n_populations * (2 * build_time + truth_time)
projected_builds["obs"] <- projected_builds["obs"] +
  sum(pilot_grid$hr != 1) * planning_time
report <- data.frame(
  quantity = c("cores", "million_row_cox_seconds", "pilot_N",
               "obs_B100_seconds", "rct_populations", "obs_populations",
               "rct_runs", "obs_runs",
               "projected_rct_hours", "projected_obs_hours",
               "projected_synthetic_total_hours"),
  value = c(n_cores, cox_time, N, rep_time, n_populations, counts,
            (projected_reps + projected_builds) / 3600,
            sum(projected_reps + projected_builds) / 3600)
)
write_csv_atomic(report, file.path(dirname(benchmark_path()), "benchmark.csv"))
save_rds_atomic(list(report = report, M = M_SUPER, seed = MASTER_SEED,
                     n_cores = n_cores, timestamp = Sys.time()),
                benchmark_path())
print(report, row.names = FALSE)
cat("Approximate projection uses the same pilot N for every observational run.\n",
    "RCT cost uses 40% of the observational pilot per row-log-row.\n",
    "Real-data time is additional, especially the 52-covariate RHC PS.\n")
