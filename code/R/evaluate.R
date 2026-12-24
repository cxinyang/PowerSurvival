# Layer 3: run identifiers, sampling, fits, checkpointing and summaries.

#' Construct a synthetic superpopulation identifier
#' @param setting List design, scenario, estimand, link and grid coordinates.
#' @return Character sp_id with fixed decimal precision.
make_superpop_id <- function(setting) {
  s <- setting
  fields <- c("design", "scenario", "estimand", "ps_link", "ps_lambda",
              "r", "phi", "hr")
  stopifnot(all(vapply(s[fields], function(x) {
    length(x) == 1 && !is.na(x)
  }, logical(1))), grepl("^[a-z0-9]+$", s$scenario))
  sprintf("%s_%s_%s_%s_r%.3f_phi%.2f_hr%.1f", s$design, s$scenario, s$estimand,
          ps_link_tag(s$ps_link, s$ps_lambda), s$r, s$phi, s$hr)
}

#' Construct a simulation run identifier
#' @param sp_id Character superpopulation or cohort identifier.
#' @param formula Character prop, schoen, freed, hl or kish.
#' @param pair_hr Optional numeric paired alternative hazard ratio.
#' @return Character run_id, including a pair tag for null runs.
make_run_id <- function(sp_id, formula, pair_hr = NULL) {
  paste0(sp_id, "_", formula,
         if (is.null(pair_hr)) "" else sprintf("_pairhr%.1f", pair_hr))
}

#' Draw replacement samples for one replicate
#' @param source_df Data frame containing binary Z.
#' @param N Positive integer sample size.
#' @param design Character rct or obs.
#' @param r Numeric design treated proportion in (0, 1).
#' @return Integer source row indices, stratified for RCT, simple for obs.
draw_replicate_rows <- function(source_df, N, design, r) {
  stopifnot(is.finite(N), N >= 2, N == round(N))
  if (design == "obs") return(sample.int(nrow(source_df), N, replace = TRUE))
  stopifnot(design == "rct")
  i1 <- which(source_df$Z == 1)
  i0 <- which(source_df$Z == 0)
  stopifnot(length(i1) > 0, length(i0) > 0)
  n1 <- round(r * N)
  c(i1[sample.int(length(i1), n1, replace = TRUE)],
    i0[sample.int(length(i0), N - n1, replace = TRUE)])
}

#' Analyze a replicate with estimated and true propensity scores
#' @param dat Sampled data frame time, delta, Z, e and PS covariates.
#' @param design Character rct or obs.
#' @param estimand Character RCT, ATE, ATO or ATT.
#' @param ps_formula PS formula, or NULL for RCT.
#' @param e_true Numeric source propensity scores for sampled rows.
#' @param ties Character Cox tie method.
#' @return Numeric n1, events1, events0, tau_est, se_est, fail_est,
#'   warn_est, warn_ps, tau_true, se_true, fail_true, warn_true,
#'   kappa1_hat, kappa0_hat, phi_hat; flags are integer-valued 0/1 or NA.
analyze_replicate <- function(dat, design, estimand, ps_formula,
                              e_true = dat$e, ties = "breslow") {
  out <- setNames(rep(NA_real_, length(REPLICATE_COLUMNS) - 3L),
                  REPLICATE_COLUMNS[-(1:3)])
  out[c("n1", "events1", "events0")] <- c(
    sum(dat$Z == 1), sum(dat$delta[dat$Z == 1]), sum(dat$delta[dat$Z == 0])
  )
  if (design == "rct") {
    fit <- fit_weighted_cox(dat$time, dat$delta, dat$Z, rep(1, nrow(dat)),
                            ties = ties)
    out[c("tau_true", "se_true", "fail_true", "warn_true")] <- fit
    return(out)
  }
  stopifnot(design == "obs")
  warn_ps <- 0L
  est <- tryCatch({
    ps <- withCallingHandlers(
      glm(ps_formula, family = binomial(), data = dat),
      warning = function(e) {
        warn_ps <<- 1L
        invokeRestart("muffleWarning")
      }
    )
    e_hat <- fitted(ps)
    stopifnot(length(e_hat) == nrow(dat))
    w <- balancing_weights(e_hat, dat$Z, estimand)
    fit <- fit_weighted_cox(dat$time, dat$delta, dat$Z, w, ties = ties)
    c(fit, kappa1_hat = 1 + var(w[dat$Z == 1]),
      kappa0_hat = 1 + var(w[dat$Z == 0]),
      phi_hat = overlap_from_ps(e_hat, mean(dat$Z)))
  }, error = function(e) c(
    tau_hat = NA_real_, se = NA_real_, fail = 1, warn = 0,
    kappa1_hat = NA_real_, kappa0_hat = NA_real_, phi_hat = NA_real_
  ))
  out[c("tau_est", "se_est", "fail_est", "warn_est", "kappa1_hat",
        "kappa0_hat", "phi_hat")] <- est
  out["warn_ps"] <- warn_ps
  true <- tryCatch({
    w <- balancing_weights(e_true, dat$Z, estimand)
    fit_weighted_cox(dat$time, dat$delta, dat$Z, w, ties = ties)
  }, error = function(e) {
    c(tau_hat = NA_real_, se = NA_real_, fail = 1, warn = 0)
  })
  out[c("tau_true", "se_true", "fail_true", "warn_true")] <- true
  out
}

#' Derive the specified deterministic replicate seed
#' @param sp_id Character superpopulation identifier.
#' @param b Positive integer replicate number.
#' @return Integer seed obtained from the first seven xxhash32 digits.
replicate_seed <- function(sp_id, b) {
  strtoi(substr(digest::digest(paste(sp_id, b), algo = "xxhash32"), 1, 7), 16L)
}

#' Read a structurally valid matching replicate cache
#' @param run One-row data frame with SCHEMA_RUNS columns.
#' @return Matching cache list; NULL for absent, corrupt or stale cache.
#' @section Files read/written:
#' Reads replicate_cache_path(run_id, study); REPLICATE_COLUMNS define reps.
read_run_cache <- function(run) {
  file <- replicate_cache_path(run$run_id, run$study)
  if (!file.exists(file)) return(NULL)
  cache <- tryCatch(readRDS(file), error = function(e) NULL)
  if (!is.list(cache) || !is.data.frame(cache$run) ||
      !is.data.frame(cache$reps)) return(NULL)
  # Caches created before tie methods were recorded used Breslow fits.
  cached_ties <- if (is.null(cache$ties)) "breslow" else cache$ties
  if (!identical(cached_ties, cox_tie_method(run$study))) return(NULL)
  fields <- c("run_id", "sp_id", "study", "design", "estimand", "r", "formula",
              "N")
  if (!all(fields %in% names(cache$run)) || nrow(cache$run) != 1 ||
      !isTRUE(all.equal(cache$run[fields], run[fields],
                        check.attributes = FALSE,
                        tolerance = 1e-12))) return(NULL)
  x <- cache$reps
  if (!identical(names(x), REPLICATE_COLUMNS)) return(NULL)
  if (anyNA(x$b) || anyDuplicated(x$b) || any(x$b < 1 | x$b != round(x$b)) ||
      anyNA(x$N) || any(x$N != run$N)) return(NULL)
  seeds <- vapply(x$b, function(b) replicate_seed(run$sp_id, b), integer(1))
  if (!identical(as.integer(x$seed), seeds)) return(NULL)
  cache
}

#' Check whether a run has all required replicate rows
#' @param run One-row data frame with SCHEMA_RUNS columns.
#' @return Logical TRUE if a matching cache covers every b in 1:B.
#' @section Files read/written:
#' Reads replicate_cache_path(run_id, study); run metadata and replicate rows.
run_is_complete <- function(run) {
  cache <- read_run_cache(run)
  !is.null(cache) && all(seq_len(run$B) %in% cache$reps$b)
}

#' Run reproducible replacement-sampling replicates with checkpoints
#' @param source_df Superpopulation or cohort with time, delta, Z, e,
#' covariates.
#' @param run One-row data frame with SCHEMA_RUNS columns; finite N and B.
#' @param ps_formula PS formula, or NULL for randomized studies.
#' @param n_cores Positive integer number of fork workers.
#' @return Data frame of B rows in REPLICATE_COLUMNS order, sorted by b.
#' @section Files read/written:
#' Reads/writes replicate_cache_path(run_id, study): list(run, reps, ties).
run_replicates <- function(source_df, run, ps_formula, n_cores) {
  stopifnot(nrow(run) == 1, run$B > 0, run$B == round(run$B),
            is.finite(run$N), run$N >= 2, n_cores >= 1)
  ties <- cox_tie_method(run$study)
  cache <- read_run_cache(run)
  reps <- if (is.null(cache)) NULL else cache$reps
  missing <- setdiff(seq_len(run$B), reps$b)
  if (length(missing)) {
    batches <- split(missing, ceiling(seq_along(missing) / 100L))
    for (batch in batches) {
      rows <- parallel::mclapply(batch, function(b) {
        seed_b <- replicate_seed(run$sp_id, b)
        set.seed(seed_b)
        ans <- tryCatch({
          idx <- draw_replicate_rows(source_df, run$N, run$design, run$r)
          analyze_replicate(source_df[idx, , drop = FALSE], run$design,
                            run$estimand, ps_formula, ties = ties)
        }, error = function(e) {
          x <- setNames(rep(NA_real_, length(REPLICATE_COLUMNS) - 3L),
                        REPLICATE_COLUMNS[-(1:3)])
          x[c("fail_true", "warn_true")] <- c(1, 0)
          if (run$design == "obs") {
            x[c("fail_est", "warn_est", "warn_ps")] <- c(1, 0, 0)
          }
          x
        })
        c(b = b, seed = seed_b, N = run$N, ans)
      }, mc.cores = n_cores, mc.set.seed = FALSE)
      if (any(vapply(rows, inherits, logical(1), "try-error")) ||
          any(vapply(rows, is.null, logical(1)))) stop("Forked worker crashed")
      add <- as.data.frame(do.call(rbind, rows))
      flag_cols <- c("b", "seed", "n1", "events1", "events0",
                     "fail_est", "warn_est", "warn_ps", "fail_true",
                     "warn_true")
      add[flag_cols] <- lapply(add[flag_cols], as.integer)
      reps <- rbind(reps, add)
      reps <- reps[order(reps$b), REPLICATE_COLUMNS, drop = FALSE]
      rownames(reps) <- NULL
      save_rds_atomic(list(run = run, reps = reps, ties = ties),
                      replicate_cache_path(run$run_id, run$study))
    }
  }
  reps[match(seq_len(run$B), reps$b), , drop = FALSE]
}

#' Summarize rejection, coverage and fitting diagnostics
#' @param reps Data frame in REPLICATE_COLUMNS, covering exactly run B rows.
#' @param run One-row data frame with SCHEMA_RUNS fields.
#' @return Data frame of SUMMARY_COLUMNS: True for RCT, Est and True for obs;
#'   rates, MCSEs, bias, SE ratio, counts and estimated weighting diagnostics.
summarize_replicates <- function(reps, run) {
  stopifnot(nrow(reps) == run$B)
  versions <- if (run$design == "rct") "True" else c("Est", "True")
  rows <- lapply(versions, function(version) {
    suffix <- tolower(version)
    tau <- reps[[paste0("tau_", suffix)]]
    se <- reps[[paste0("se_", suffix)]]
    fail <- reps[[paste0("fail_", suffix)]]
    warn <- reps[[paste0("warn_", suffix)]]
    ok <- !is.na(fail) & fail == 0 & is.finite(tau) & is.finite(se)
    n <- sum(ok)
    reject <- sum(rejections(reps, run, suffix))
    rate <- reject / run$B
    conv <- if (n) reject / n else NA_real_
    coverage <- if (n) mean(abs(tau[ok] - run$tau_target) <=
                             qnorm(0.975) * se[ok]) else NA_real_
    emp_sd <- if (n > 1) sd(tau[ok]) else NA_real_
    emp_rate <- if (n > 1 && emp_sd > 0) {
      mean(run$tau_sign * tau[ok] / emp_sd > Z_ALPHA)
    } else NA_real_
    data.frame(
      ps_version = ps_label(version, run$study), reject_rate = rate,
      reject_rate_mcse = sqrt(rate * (1 - rate) / run$B),
      reject_rate_conv = conv,
      reject_rate_conv_mcse = if (n) sqrt(conv * (1 - conv) / n) else NA_real_,
      reject_rate_empse = emp_rate, coverage = coverage,
      coverage_mcse = if (n) sqrt(coverage * (1 - coverage) / n) else NA_real_,
      bias = if (n) mean(tau[ok]) - run$tau_target else NA_real_,
      bias_mcse = emp_sd / sqrt(n),
      se_ratio = if (n > 1 && emp_sd > 0) mean(se[ok]) / emp_sd else NA_real_,
      n_conv = as.integer(n), n_fail = as.integer(run$B - n),
      n_warn = as.integer(sum(warn == 1, na.rm = TRUE)),
      n_warn_ps = if (version == "Est") {
        as.integer(sum(reps$warn_ps == 1, na.rm = TRUE))
      } else NA_integer_,
      kappa1_hat_mean = if (version == "Est") {
        finite_mean(reps$kappa1_hat)
      } else NA_real_,
      kappa0_hat_mean = if (version == "Est") {
        finite_mean(reps$kappa0_hat)
      } else NA_real_,
      phi_hat_mean = if (version == "Est") {
        finite_mean(reps$phi_hat)
      } else NA_real_
    )
  })
  do.call(rbind, rows)
}

#' Average available finite diagnostics
#' @param x Numeric vector, possibly entirely missing.
#' @return Numeric mean over finite entries, or NA if none exist.
finite_mean <- function(x) {
  if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
}

#' Summarize completed runs and join truth and paired plans
#' @param runs Data frame of SCHEMA_RUNS rows, possibly a study subset.
#' @param pops Data frame in SCHEMA_SUPERPOPS or SCHEMA_COHORTS.
#' @param study Character rct, obs, colon or rhc.
#' @param compare Also export paired results for all available alternatives.
#' @return Invisible summary CSV path. Warns about incomplete requested runs.
#' @section Files read/written:
#' Reads replicate RDS files and upserts results/<study>/summary.csv using
#' SCHEMA_SUMMARY; null truth uses sp_id and plans use pair_sp_id.
collect_run_summaries <- function(runs, pops, study, compare = FALSE) {
  if (compare) {
    stopifnot(study %in% c("obs", "rhc"))
    indicators <- new.env(parent = emptyenv())
  }
  file <- file.path("results", study, "summary.csv")
  if (!nrow(runs)) return(invisible(file))
  stopifnot(!anyDuplicated(pops$sp_id), all(runs$study == study))
  rows <- lapply(seq_len(nrow(runs)), function(i) {
    run <- runs[i, , drop = FALSE]
    cache <- read_run_cache(run)
    b <- seq_len(run$B)
    if (is.null(cache) || !all(b %in% cache$reps$b)) return(NULL)
    reps <- cache$reps[match(b, cache$reps$b), , drop = FALSE]
    if (compare && is.na(run$pair_sp_id)) {
      indicators[[run$run_id]] <- cbind(Est = rejections(reps, run, "est"),
                                         True = rejections(reps, run, "true"))
    }
    cbind(run[rep(1, if (run$design == "obs") 2 else 1), , drop = FALSE],
          summarize_replicates(reps, run))
  })
  if (compare) write_method_comparisons(runs, pops, study, indicators)
  incomplete <- runs$run_id[vapply(rows, is.null, logical(1))]
  if (length(incomplete) && file.exists(file)) {
    old <- read_csv_if_exists(file, SCHEMA_SUMMARY)
    keep <- !old$run_id %in% incomplete
    if (any(!keep)) write_csv_atomic(old[keep, , drop = FALSE], file)
  }
  out <- do.call(rbind, rows)
  if (nrow(runs) > length(incomplete)) {
    plan_cols <- intersect(PLAN_COLUMNS, names(pops))
    truth_cols <- setdiff(names(pops), c("design", "estimand", "r", plan_cols))
    out <- merge(out, pops[truth_cols], by = "sp_id", all.x = TRUE,
                 sort = FALSE)
    if (length(plan_cols)) {
      out$plan_sp_id <- ifelse(is.na(out$pair_sp_id), out$sp_id, out$pair_sp_id)
      plans <- pops[c("sp_id", plan_cols)]
      names(plans)[1] <- "plan_sp_id"
      out <- merge(out, plans, by = "plan_sp_id", all.x = TRUE, sort = FALSE)
      out$plan_sp_id <- NULL
    }
    out <- out[intersect(names(SCHEMA_SUMMARY), names(out))]
    upsert_csv_rows(out, file, c("run_id", "ps_version"), SCHEMA_SUMMARY)
  }
  if (length(incomplete)) {
    warning("Skipped ", length(incomplete), " incomplete run(s): ",
            paste(head(incomplete, 5L), collapse = ", "),
            if (length(incomplete) > 5L) ", ...", call. = FALSE)
  }
  invisible(file)
}

#' Invalidate results affected by changed settings
#' @param sp_ids Character changed superpopulation identifiers.
#' @param study Character rct, obs, colon or rhc.
#' @return Invisible vector of invalidated run identifiers.
#' @section Files read/written:
#' Removes affected replicate RDS; rewrites SCHEMA_RUNS and SCHEMA_SUMMARY
#' CSVs under results/<study>, including runs paired to changed populations.
invalidate_runs <- function(sp_ids, study) {
  file <- file.path("results", study, "runs.csv")
  runs <- read_csv_if_exists(file, SCHEMA_RUNS)
  hit <- runs$sp_id %in% sp_ids | runs$pair_sp_id %in% sp_ids
  ids <- runs$run_id[hit]
  comparison_file <- file.path("results", study, "comparisons.csv")
  if (file.exists(comparison_file)) {
    comparisons <- read.csv(comparison_file)
    write_csv_atomic(comparisons[!comparisons$sp_id %in% sp_ids, ], comparison_file)
  }
  for (id in ids) {
    cache <- replicate_cache_path(id, study)
    if (file.exists(cache) && !file.remove(cache)) stop("Cannot remove ", cache)
  }
  write_csv_atomic(runs[!hit, , drop = FALSE], file)
  file <- file.path("results", study, "summary.csv")
  summary <- read_csv_if_exists(file, SCHEMA_SUMMARY)
  hit <- summary$run_id %in% ids | summary$sp_id %in% sp_ids |
    summary$pair_sp_id %in% sp_ids
  write_csv_atomic(summary[!hit, , drop = FALSE], file)
  invisible(ids)
}

#' Synchronize the full settings grid and clear obsolete checkpoints
#' @param settings Full synthetic population grid with SETTING_COLUMNS.
#' @param study Character rct or obs.
#' @return Invisible superpopulation CSV path.
#' @section Files read/written:
#' Upserts SCHEMA_SUPERPOPS; prunes invalidated runs and SCHEMA_CHECKS rows.
sync_settings <- function(settings, study) {
  stopifnot(all(SETTING_COLUMNS %in% names(settings)),
            !anyNA(settings$sp_id), all(nzchar(settings$sp_id)),
            !anyDuplicated(settings$sp_id), all(settings$design == study))
  file <- file.path("results", study, "superpops.csv")
  old <- read_csv_if_exists(file, SCHEMA_SUPERPOPS)
  common <- intersect(settings$sp_id, old$sp_id)
  changed <- common[vapply(common, function(id) {
    a <- old[match(id, old$sp_id), SETTING_COLUMNS, drop = FALSE]
    b <- settings[match(id, settings$sp_id), SETTING_COLUMNS, drop = FALSE]
    !isTRUE(all.equal(a, b, check.attributes = FALSE, tolerance = 1e-12))
  }, logical(1))]
  dropped <- setdiff(old$sp_id, settings$sp_id)
  if (length(c(changed, dropped))) {
    invalid <- c(changed, dropped)
    invalidate_runs(invalid, study)
    check_file <- checks_path(study)
    if (file.exists(check_file)) {
      checks <- read_csv_if_exists(check_file, SCHEMA_CHECKS)
      write_csv_atomic(checks[!checks$sp_id %in% invalid, ], check_file)
    }
  }
  if (length(dropped)) {
    write_csv_atomic(old[!old$sp_id %in% dropped, , drop = FALSE], file)
  }
  if (length(changed)) {
    clear_csv_columns(file, data.frame(sp_id = changed),
                      c(TRUTH_COLUMNS, PLAN_COLUMNS), SCHEMA_SUPERPOPS)
  }
  upsert_csv_rows(settings, file, "sp_id", SCHEMA_SUPERPOPS)
}

# A stable identifier across write.csv/read.csv round trips. write.csv keeps 15
# significant digits, so apply the same rounding before hashing: in-memory and
# re-read values then give the same nine-digit string. Check integer N separately.
plan_signature <- function(plan) {
  values <- signif(unlist(plan[OBS_PLAN]), 15)
  digest::digest(sprintf("%.9g", values), algo = "xxhash64")
}

population_ready <- function(x) {
  truth <- unlist(x[c("tau_M", "V_PM", "dbar1", "dbar0")])
  if (!all(is.finite(truth))) return(FALSE)
  if (x$hr == 1) return(TRUE)
  required <- if (x$estimand == "ATE") OBS_PLAN else
    setdiff(OBS_PLAN, c("R2_ZX", "vif_hl", "V_hl"))
  # Synthetic planning targets the true marginal effect. This also rejects rows
  # planned with an earlier fitted effect.
  all(is.finite(unlist(x[required]))) && x$tau_plan < 0 &&
    abs(x$tau_plan - x$tau_M) < 1e-12 &&
    identical(x$plan_id, plan_signature(x))
}

obs_runs <- function(pops) {
  grid <- build_settings_grid("obs")
  ids <- vapply(seq_len(nrow(grid)), function(i) {
    make_superpop_id(as.list(grid[i, ]))
  }, character(1))
  stopifnot(!anyDuplicated(pops$sp_id), setequal(pops$sp_id, ids))
  out <- list()
  for (i in which(pops$hr != 1)) {
    x <- pops[i, ]
    if (!population_ready(x)) stop("Incomplete plan for ", x$sp_id)
    ns <- obs_sample_sizes(x[OBS_PLAN], x$estimand)
    stopifnot(all(unlist(x[names(ns)]) == ns))
    for (formula in obs_methods(x$estimand)) {
      out[[length(out) + 1L]] <- data.frame(
        run_id = make_run_id(x$sp_id, formula), sp_id = x$sp_id,
        study = "obs", design = "obs", estimand = x$estimand, r = x$r,
        formula = formula, N = ns[[paste0("N_", formula)]], B = B_REP,
        tau_target = x$tau_M, tau_sign = -1, pair_sp_id = NA_character_
      )
    }
    if (x$scenario %in% SCENARIOS_OBS$scenario[SCENARIOS_OBS$null]) {
      null_id <- make_superpop_id(modifyList(as.list(x), list(hr = 1)))
      null <- pops[match(null_id, pops$sp_id), ]
      stopifnot(null$hr == 1, population_ready(null))
      out[[length(out) + 1L]] <- data.frame(
        run_id = make_run_id(null_id, "prop", x$hr), sp_id = null_id,
        study = "obs", design = "obs", estimand = x$estimand, r = x$r,
        formula = "prop", N = x$N_prop, B = B_REP, tau_target = 0,
        tau_sign = -1, pair_sp_id = x$sp_id
      )
    }
  }
  runs <- do.call(rbind, out)
  stopifnot(!anyDuplicated(runs$run_id), setequal(pops$sp_id, runs$sp_id))
  runs[order(runs$run_id), RUN_COLUMNS]
}

# Both procedures draw the same seeded sample prefix in replicate b. Keep
# failures in the denominator, exactly as for the primary rejection rate.
rejections <- function(reps, run, suffix) {
  tau <- reps[[paste0("tau_", suffix)]]
  se <- reps[[paste0("se_", suffix)]]
  fail <- reps[[paste0("fail_", suffix)]]
  ok <- !is.na(fail) & fail == 0 & is.finite(tau) & is.finite(se)
  reject <- ok & run$tau_sign * tau / se > Z_ALPHA
  reject[is.na(reject)] <- FALSE
  reject
}

ps_label <- function(version, study) {
  if (study == "rhc" && version == "True") "Fixed cohort PS" else version
}

# One row per available competitor vs proposed and analysis version.
# Null populations only have a proposed run and are summarized separately.
write_method_comparisons <- function(runs, pops, study, indicators) {
  file <- file.path("results", study, "comparisons.csv")
  rows <- list()
  alt <- runs[is.na(runs$pair_sp_id), ]
  for (id in unique(alt$sp_id)) {
    group <- alt[alt$sp_id == id, ]
    prop <- group[group$formula == "prop", ]
    if (!nrow(prop)) next
    a <- indicators[[prop$run_id]]
    if (is.null(a)) next
    for (i in which(group$formula != "prop")) {
      other <- group[i, ]
      b <- indicators[[other$run_id]]
      if (is.null(b)) next
      stopifnot(identical(dim(a), dim(b)), prop$tau_sign == other$tau_sign)
      for (v in c("Est", "True")) {
        difference <- b[, v] - a[, v]
        pa <- mean(a[, v])
        pb <- mean(b[, v])
        rows[[length(rows) + 1L]] <- data.frame(
          sp_id = id, estimand = prop$estimand, formula = other$formula,
          ps_version = ps_label(v, study), B = prop$B,
          N_prop = prop$N, N_other = other$N, delta_N = other$N - prop$N,
          power_prop = pa, power_other = pb,
          error_prop_pp = 100 * (pa - POWER), error_other_pp = 100 * (pb - POWER),
          abs_error_prop_pp = 100 * abs(pa - POWER),
          abs_error_other_pp = 100 * abs(pb - POWER),
          delta_power_pp = 100 * mean(difference),
          paired_mcse_pp = 100 * sd(difference) / sqrt(prop$B)
        )
      }
    }
  }
  if (length(rows)) {
    out <- do.call(rbind, rows)
    fields <- intersect(c("scenario", "r", "phi", "hr", "r_plan", "phi_plan",
                          "tau_plan"), names(pops))
    details <- pops[match(out$sp_id, pops$sp_id), fields, drop = FALSE]
    rownames(details) <- NULL
    write_csv_atomic(cbind(out, details), file)
  } else if (file.exists(file)) {
    file.remove(file)
  }
  invisible(file)
}
