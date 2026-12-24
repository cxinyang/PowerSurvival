# Colon trial resampling: Obs versus Lev+5FU, recurrence and death.
# Reads survival::colon and replicate caches; writes results/colon/ CSVs.

# Chunk 1: Load modules, choose cores and establish paths relative to code/.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
script <- gsub("~+~", " ", script, fixed = TRUE)
code_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
root <- normalizePath(file.path(code_dir, ".."))
.libPaths(c(file.path(root, ".library"), .libPaths()))
source(file.path(code_dir, "R/utils.R"))
source(file.path(code_dir, "R/dgp.R"))
source(file.path(code_dir, "R/evaluate.R"))
setwd(simulation_work_dir(root))
n_cores <- as.integer(Sys.getenv("SIM_N_CORES", "16"))
chunks <- as.integer(strsplit(Sys.getenv("SIM_CHUNKS", "1,2,3,4,5,6,7,8"),
                              ",")[[1]])
stopifnot(n_cores >= 1, all(chunks %in% 1:8))
T_DAG <- 3.5 * 365.25
r_vals <- c(1/3, 1/2, 2/3)
cohort_file <- "results/colon/cohorts.csv"
run_file <- "results/colon/runs.csv"

# Chunks 2 and 3 always run to prepare inputs for the selected chunks.
# Chunk 2: Preserve archived treatment/endpoint selection and 3.5-year cutoff.
colon_sub <- subset(survival::colon, rx %in% c("Obs", "Lev+5FU"))
colon_sub$Z <- as.integer(colon_sub$rx == "Lev+5FU")
colon_sub$time_original <- colon_sub$time
colon_sub$time5 <- pmin(colon_sub$time, T_DAG)
colon_sub$delta5 <- as.integer(colon_sub$status == 1 &
                               colon_sub$time <= T_DAG)
colon_sub$time <- colon_sub$time5
colon_sub$delta <- colon_sub$delta5
rec <- subset(colon_sub, etype == 1)
dth <- subset(colon_sub, etype == 2)
rec$e <- mean(rec$Z)
dth$e <- mean(dth$Z)
cohorts <- list(recurrence = rec, death = dth)

# Chunk 3: Retain endpoint-specific cohort effects, event rates and KM inputs.
inputs_by_endpoint <- list()
for (endpoint in names(cohorts)) {
  dat <- cohorts[[endpoint]]
  fit <- survival::coxph(survival::Surv(time5, delta5) ~ Z, data = dat)
  tau <- unname(coef(fit)["Z"])
  km <- survival::survfit(survival::Surv(time5, delta5) ~ 1,
                         data = dat[dat$Z == 0, ])
  s0 <- unname(summary(km, times = T_DAG)$surv)
  stopifnot(length(s0) == 1, is.finite(tau))
  inputs_by_endpoint[[endpoint]] <- list(
    phi = 1, a = NA_real_, b = NA_real_, tau = tau,
    d1 = mean(dat$delta[dat$Z == 1]), d0 = mean(dat$delta[dat$Z == 0]),
    F0_tdag = s0,
    p_lost = mean(dat$status == 0 & dat$time_original < T_DAG)
  )
}

# Chunk 4: Checkpoint cohort inputs and planned sample sizes for each
# allocation.
if (4L %in% chunks) {
  for (endpoint in names(cohorts)) {
    dat <- cohorts[[endpoint]]
    for (r in r_vals) {
      inputs <- c(list(r = r), inputs_by_endpoint[[endpoint]])
      ns <- planned_sample_sizes("rct", "RCT", inputs)
      row <- data.frame(
        sp_id = sprintf("colon_%s_r%.3f", endpoint, r), cohort = "colon",
        endpoint = endpoint, design = "rct", estimand = "RCT", r = r,
        n_total = nrow(dat), n_treated = sum(dat$Z),
        n_control = sum(dat$Z == 0), t_dag = T_DAG,
        tau = inputs$tau, hr = exp(inputs$tau), d1 = inputs$d1,
        d0 = inputs$d0, dbar1 = inputs$d1, dbar0 = inputs$d0,
        F0_tdag = inputs$F0_tdag, p_lost = inputs$p_lost, phi = 1,
        a = NA_real_, b = NA_real_, kappa1_beta = 1, kappa0_beta = 1,
        # Hsieh-Lavori is an observational ATE competitor with no randomized
        # counterpart: written as NA so a stale value cannot survive an upsert.
        N_hl = NA_real_
      )
      for (nm in names(ns)) row[[nm]] <- ns[[nm]]
      stopifnot(!"N_hl" %in% names(ns))
      old <- read_csv_if_exists(cohort_file, SCHEMA_COHORTS)
      idx <- match(row$sp_id, old$sp_id)
      if (!is.na(idx) && !isTRUE(all.equal(
        old[idx, names(row)], row, check.attributes = FALSE, tolerance = 1e-12
      ))) invalidate_runs(row$sp_id, "colon")
      upsert_csv_rows(row, cohort_file, "sp_id", SCHEMA_COHORTS)
    }
  }
}

# Chunk 5: Persist run metadata for inspection.
if (5L %in% chunks) {
  pops <- read_csv_if_exists(cohort_file, SCHEMA_COHORTS)
  for (i in seq_len(nrow(pops))) {
    x <- as.list(pops[i, ])
    for (formula in c("prop", "schoen", "freed")) {
      run <- data.frame(
        run_id = make_run_id(x$sp_id, formula), sp_id = x$sp_id,
        study = "colon", design = "rct", estimand = "RCT",
        r = x$r, formula = formula,
        N = x[[paste0("N_", formula)]], B = B_REP, tau_target = x$tau,
        tau_sign = sign(x$tau), pair_sp_id = NA_character_
      )
      upsert_csv_rows(run, run_file, "run_id", SCHEMA_RUNS)
    }
  }
}

# Chunk 6: Run stratified resampling from the saved run metadata.
if (6L %in% chunks) {
  if (!file.exists(benchmark_path())) {
    stop("Run code/benchmark.R and inspect its timing projection first")
  }
  runs <- read_csv_if_exists(run_file, SCHEMA_RUNS)
  pops <- read_csv_if_exists(cohort_file, SCHEMA_COHORTS)
  for (i in seq_len(nrow(runs))) {
    x <- pops[match(runs$sp_id[i], pops$sp_id), ]
    invisible(run_replicates(cohorts[[x$endpoint]], runs[i, , drop = FALSE],
                             NULL, n_cores))
  }
}

# Chunk 7: Compute one-sided power, coverage and diagnostics from caches.
if (7L %in% chunks) {
  runs <- read_csv_if_exists(run_file, SCHEMA_RUNS)
  collect_run_summaries(runs,
                        read_csv_if_exists(cohort_file, SCHEMA_COHORTS),
                        "colon")
}

# Chunk 8: Inspect the persisted readable endpoint and allocation rows.
if (8L %in% chunks) {
  out <- read_csv_if_exists(cohort_file, SCHEMA_COHORTS)
  print(out, row.names = FALSE)
}
