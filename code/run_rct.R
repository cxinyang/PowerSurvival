# RCT simulation executive; chunks may be selected with SIM_CHUNKS.
# Reads base/PS/replicate caches; writes results/rct/ CSVs and caches.

# Chunk 1: Establish paths, load modules and check the benchmark checkpoint.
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
chunks <- as.integer(strsplit(
  Sys.getenv("SIM_CHUNKS", "1,2,3,4,5,6,7"), ","
)[[1]])
stopifnot(n_cores >= 1, all(chunks %in% 1:7))
study_dirs <- c("rct", "obs", "colon", "rhc")
table_dirs <- unique(vapply(study_dirs, table_group, character(1)))
dirs <- c(file.path("results", study_dirs),
          file.path("results", "tables", table_dirs),
          file.path("cache", "replicates", study_dirs))
for (dir in dirs) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
pop_file <- "results/rct/superpops.csv"
run_file <- "results/rct/runs.csv"
if (any(chunks %in% c(3, 6))) {
  if (!file.exists(benchmark_path())) {
    stop("Run code/benchmark.R and inspect its timing projection first")
  }
  base_file <- base_draws_path()
  base <- if (file.exists(base_file)) readRDS(base_file) else {
    generate_base_draws(M_SUPER, MASTER_SEED)
  }
  stopifnot(nrow(base$X) == M_SUPER, base$seed == MASTER_SEED,
            identical(base$RNGkind, RNGkind()))
}

# Chunk 2: Persist the full alternative/null grid and invalidate changed rows.
if (2L %in% chunks) {
  grid <- build_settings_grid("rct")
  grid$sp_id <- vapply(seq_len(nrow(grid)), function(i) {
    make_superpop_id(as.list(grid[i, ]))
  }, character(1))
  sync_settings(grid[SETTING_COLUMNS], "rct")
}

# Chunk 3: Build one population at a time and immediately checkpoint truth.
if (3L %in% chunks) {
  check_file <- checks_path("rct")
  if (!file.exists(check_file)) {
    write_csv_atomic(read_csv_if_exists(check_file, SCHEMA_CHECKS),
                     check_file)
  }
  pops <- read_csv_if_exists(pop_file, SCHEMA_SUPERPOPS)
  for (i in seq_len(nrow(pops))) {
    if (is.finite(pops$tau_M[i])) next
    setting <- as.list(pops[i, SETTING_COLUMNS])
    ps <- tune_ps_model(base, setting$r, setting$phi,
                        setting$ps_link, setting$ps_lambda)
    superpop <- build_superpop(base, setting, ps)
    truth <- compute_superpop_truth(superpop, setting)
    record_superpop_checks(truth, "rct")
    upsert_csv_rows(truth, pop_file, "sp_id", SCHEMA_SUPERPOPS)
    rm(superpop)
    gc(verbose = FALSE)
  }
}

# Chunk 4: Compute design Ns, expected power and observed-arm event counts.
if (4L %in% chunks) {
  pops <- read_csv_if_exists(pop_file, SCHEMA_SUPERPOPS)
  for (i in which(pops$hr != 1)) {
    x <- as.list(pops[i, ])
    if (!is.finite(x$tau_M)) stop("Truth missing for ", x$sp_id)
    inputs <- list(r = x$r, phi = x$phi, a = x$a, b = x$b,
                   tau = x$tau_M, d1 = x$d1, d0 = x$d0,
                   F0_tdag = x$F0_tdag_real, p_lost = x$p_real)
    ns <- planned_sample_sizes("rct", x$estimand, inputs)
    row <- data.frame(sp_id = x$sp_id)
    for (nm in names(ns)) {
      formula <- sub("^N_", "", nm)
      row[[nm]] <- ns[[nm]]
      row[[paste0("asym_power_", formula)]] <- asymptotic_power(
        ns[[nm]], x$tau_M, x$V_PM
      )
      row[[paste0("expected_events1_", formula)]] <- ns[[nm]] * x$r * x$dbar1
      row[[paste0("expected_events0_", formula)]] <-
        ns[[nm]] * (1 - x$r) * x$dbar0
    }
    upsert_csv_rows(row, pop_file, "sp_id", SCHEMA_SUPERPOPS)
  }
}

# Chunk 5: Upsert alternative runs and null runs paired to proposed designs.
if (5L %in% chunks) {
  pops <- read_csv_if_exists(pop_file, SCHEMA_SUPERPOPS)
  for (i in which(pops$hr != 1)) {
    x <- as.list(pops[i, ])
    formulas <- c("prop", "schoen", "freed")
    for (formula in formulas) {
      row <- data.frame(
        run_id = make_run_id(x$sp_id, formula), sp_id = x$sp_id,
        study = "rct", design = x$design, estimand = x$estimand,
        r = x$r, formula = formula,
        N = x[[paste0("N_", formula)]], B = B_REP, tau_target = x$tau_M,
        tau_sign = sign(x$tau_M), pair_sp_id = NA_character_
      )
      stopifnot(is.finite(row$N), row$tau_sign != 0)
      upsert_csv_rows(row, run_file, "run_id", SCHEMA_RUNS)
    }
    if (x$scenario %in% SCENARIOS_RCT$scenario[SCENARIOS_RCT$null] &&
        round(x$hr, 1) %in% HR_REPORTED) {
      null_id <- make_superpop_id(modifyList(x, list(hr = 1)))
      stopifnot(null_id %in% pops$sp_id)
      row <- data.frame(
        run_id = make_run_id(null_id, "prop", x$hr), sp_id = null_id,
        study = "rct", design = x$design, estimand = x$estimand,
        r = x$r, formula = "prop",
        N = x$N_prop, B = B_REP, tau_target = 0,
        tau_sign = sign(x$tau_M), pair_sp_id = x$sp_id
      )
      upsert_csv_rows(row, run_file, "run_id", SCHEMA_RUNS)
    }
  }
}

# Chunk 6: Rebuild only populations whose run caches still need work.
if (6L %in% chunks) {
  pops <- read_csv_if_exists(pop_file, SCHEMA_SUPERPOPS)
  runs <- read_csv_if_exists(run_file, SCHEMA_RUNS)
  for (id in unique(runs$sp_id)) {
    these <- runs[runs$sp_id == id, , drop = FALSE]
    needed <- vapply(seq_len(nrow(these)), function(i) {
      !run_is_complete(these[i, , drop = FALSE])
    }, logical(1))
    if (!any(needed)) next
    setting <- as.list(pops[match(id, pops$sp_id), SETTING_COLUMNS])
    ps <- tune_ps_model(base, setting$r, setting$phi,
                        setting$ps_link, setting$ps_lambda)
    superpop <- build_superpop(base, setting, ps)
    for (i in which(needed)) {
      invisible(run_replicates(superpop$df, these[i, , drop = FALSE],
                               NULL, n_cores))
    }
    rm(superpop)
    gc(verbose = FALSE)
  }
}

# Chunk 7: Summarize caches and join each null run to its paired plan.
if (7L %in% chunks) {
  collect_run_summaries(read_csv_if_exists(run_file, SCHEMA_RUNS),
                        read_csv_if_exists(pop_file, SCHEMA_SUPERPOPS),
                        "rct")
}
