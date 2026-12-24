# OBS simulation executive; chunks may be selected with SIM_CHUNKS.
# Reads base/PS/replicate caches; writes results/obs/ CSVs and caches.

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
  Sys.getenv("SIM_CHUNKS", "1,2,3,4,5,6,7,8"), ","
)[[1]])
stopifnot(n_cores >= 1, all(chunks %in% 1:8))
study_dirs <- c("rct", "obs", "colon", "rhc")
table_dirs <- unique(vapply(study_dirs, table_group, character(1)))
dirs <- c(file.path("results", study_dirs),
          file.path("results", "tables", table_dirs),
          file.path("cache", "replicates", study_dirs))
for (dir in dirs) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
pop_file <- "results/obs/superpops.csv"
run_file <- "results/obs/runs.csv"
if (any(chunks %in% c(3, 4, 7))) {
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
  grid <- build_settings_grid("obs")
  grid$sp_id <- vapply(seq_len(nrow(grid)), function(i) {
    make_superpop_id(as.list(grid[i, ]))
  }, character(1))
  sync_settings(grid[SETTING_COLUMNS], "obs")
}

# Chunk 3: Calibrate each DGP and export diagnostic tails separately.
if (3L %in% chunks) {
  links <- unique(SCENARIOS_OBS[c("ps_link", "ps_lambda")])
  ids <- character()
  for (i in seq_len(nrow(links))) {
    for (r in R_GRID) {
      for (phi in PHI_GRID) {
        ps <- tune_ps_model(base, r, phi, links$ps_link[i], links$ps_lambda[i])
        ids <- c(ids, ps$ps_id)
      }
    }
  }
  write_ps_tails(base, ids)
}

# Chunk 4: Share fitted quantities only when X and Z are identical. Survival
# outcomes can differ across estimands, even within a single treatment model.
if (4L %in% chunks) {
  check_file <- checks_path("obs")
  if (!file.exists(check_file)) {
    write_csv_atomic(read_csv_if_exists(check_file, SCHEMA_CHECKS), check_file)
  }
  pops <- read_csv_if_exists(pop_file, SCHEMA_SUPERPOPS)
  stopifnot(nrow(pops) > 0)
  keys <- mapply(make_ps_id, pops$r, pops$phi, pops$ps_link, pops$ps_lambda)
  pending <- which(!vapply(seq_len(nrow(pops)), function(i) {
    population_ready(pops[i, ])
  }, logical(1)))
  # Drop stale alternative and paired-null results before replacing inputs.
  if (length(pending) && file.exists(run_file)) {
    invalidate_runs(pops$sp_id[pending], "obs")
  }
  for (group in split(pending, keys[pending])) {
    first <- pops[group[1], ]
    ps <- tune_ps_model(base, first$r, first$phi, first$ps_link, first$ps_lambda)
    ref <- NULL
    for (i in group) {
      setting <- as.list(pops[i, SETTING_COLUMNS])
      superpop <- build_superpop(base, setting, ps)
      truth <- compute_superpop_truth(superpop, setting)
      record_superpop_checks(truth, "obs")
      # Start with a clean row, including typed missing N fields until chunk 5.
      row <- pops[i, ]
      row[PLAN_COLUMNS] <- NA
      row[names(truth)] <- truth
      if (setting$hr != 1) {
        observed <- superpop$df[all.vars(PS_FORMULA_SYN)]
        plan <- tryCatch({
          if (is.null(ref)) ref <- synthetic_reference(observed)
          stopifnot(identical(ref$observed, observed))
          # Variance inputs come from observed columns; the effect to detect
          # is the true marginal log HR, the same target used for coverage.
          observed_plan(ref, superpop$df$time, superpop$df$delta,
                        setting$estimand, tau = truth$tau_M)$plan
        }, error = function(e) stop(setting$sp_id, ": ", conditionMessage(e)))
        row[OBS_PLAN] <- plan
        row$plan_id <- plan_signature(plan)
        rm(observed)
      }
      upsert_csv_rows(row, pop_file, "sp_id", SCHEMA_SUPERPOPS)
      rm(superpop)
      gc(verbose = FALSE)
    }
    rm(ref)
  }
}

# Chunk 5: N uses observed inputs only. True-weight power is diagnostic.
if (5L %in% chunks) {
  pops <- read_csv_if_exists(pop_file, SCHEMA_SUPERPOPS)
  stopifnot(nrow(pops) > 0)
  changed <- character()
  for (i in which(pops$hr != 1)) {
    x <- pops[i, ]
    if (!population_ready(x)) stop("Run chunk 4 for ", x$sp_id)
    ns <- obs_sample_sizes(x[OBS_PLAN], x$estimand)
    if (anyNA(x[names(ns)]) || any(unlist(x[names(ns)]) != ns)) {
      changed <- c(changed, x$sp_id)
    }
    for (nm in names(ns)) {
      formula <- sub("^N_", "", nm)
      pops[[nm]][i] <- ns[[nm]]
      pops[[paste0("asym_power_", formula)]][i] <-
        asymptotic_power(ns[[nm]], x$tau_M, x$V_PM)
      pops[[paste0("expected_events1_", formula)]][i] <-
        ns[[nm]] * x$r_plan * x$dbar1
      pops[[paste0("expected_events0_", formula)]][i] <-
        ns[[nm]] * (1 - x$r_plan) * x$dbar0
    }
  }
  if (length(changed) && file.exists(run_file)) invalidate_runs(changed, "obs")
  write_csv_atomic(pops, pop_file)
}

# Chunk 6: Rebuild the run list in one atomic write, including paired nulls.
if (6L %in% chunks) {
  pops <- read_csv_if_exists(pop_file, SCHEMA_SUPERPOPS)
  runs <- obs_runs(pops)
  write_csv_atomic(runs, run_file)
}

# A resume may start directly at chunk 7 or 8. Require current run metadata.
if (any(chunks %in% 7:8)) {
  pops <- read_csv_if_exists(pop_file, SCHEMA_SUPERPOPS)
  runs <- read_csv_if_exists(run_file, SCHEMA_RUNS)
  if (!isTRUE(all.equal(runs, obs_runs(pops), tolerance = 1e-12,
                        check.attributes = FALSE))) {
    stop("Run observational planning chunks 2-6 before resuming")
  }
}

# Chunk 7: Rebuild only populations whose run caches still need work.
if (7L %in% chunks) {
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
                               PS_FORMULA_SYN, n_cores))
    }
    rm(superpop)
    gc(verbose = FALSE)
  }
}

# Chunk 8: Summarize caches and join each null run to its paired plan.
if (8L %in% chunks) {
  collect_run_summaries(runs, pops, "obs", compare = TRUE)
}
