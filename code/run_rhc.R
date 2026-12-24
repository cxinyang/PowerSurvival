# RHC cohort resampling with the archived 52-covariate PS specification.
# Reads data/rhc.csv and caches; writes results/rhc/ CSVs.

# Chunk 1: Load modules and establish paths relative to code/.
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
chunks <- as.integer(strsplit(Sys.getenv("SIM_CHUNKS", "1,2,3,4,5,6,7,8,9"),
                              ",")[[1]])
stopifnot(n_cores >= 1, all(chunks %in% 1:9))
T_END <- 180
cohort_file <- "results/rhc/cohorts.csv"
run_file <- "results/rhc/runs.csv"

# Chunks 2 to 4 always run to prepare inputs for the selected chunks.
# Chunk 2: Download once and preserve archived cohort and dummy preparation.
if (!file.exists("data/rhc.csv")) {
  dir.create("data", showWarnings = FALSE, recursive = TRUE)
  download.file("https://hbiostat.org/data/repo/rhc.csv", "data/rhc.csv.tmp",
                mode = "wb")
  stopifnot(file.rename("data/rhc.csv.tmp", "data/rhc.csv"))
}
rhc <- read.csv("data/rhc.csv", header = TRUE)
stopifnot(nrow(rhc) == 5735)
rhc$Z         <- as.integer(rhc$swang1 == "RHC")     # 1 = RHC, 0 = No RHC
rhc$time_raw  <- ifelse(rhc$death == "Yes",
# days from admission to death
                        rhc$dthdte   - rhc$sadmdte,
# days from admission to last contact
                        rhc$lstctdte - rhc$sadmdte)
rhc$time_end  <- pmin(rhc$time_raw, T_END)
rhc$delta_end <- as.integer(rhc$death == "Yes" & rhc$time_raw <= T_END)

# --- Dummy variables for multi-level categoricals ----------------------------
# cat1: primary disease category; reference = ARF + sparse categories
rhc$cat1_copd    <- as.integer(rhc$cat1 == "COPD")
rhc$cat1_mosfsep <- as.integer(rhc$cat1 == "MOSF w/Sepsis")
rhc$cat1_chf     <- as.integer(rhc$cat1 == "CHF")
rhc$cat1_coma    <- as.integer(rhc$cat1 == "Coma")
rhc$cat1_cirr    <- as.integer(rhc$cat1 == "Cirrhosis")

# cat2: secondary disease category; NA = no secondary diagnosis → 0
rhc$cat2_mosfsep <- as.integer(!is.na(rhc$cat2) & rhc$cat2 == "MOSF w/Sepsis")
rhc$cat2_mosfmal <- as.integer(
  !is.na(rhc$cat2) & rhc$cat2 == "MOSF w/Malignancy"
)

# Insurance and cancer status
rhc$ins_caid     <- as.integer(rhc$ninsclas == "Medicaid")            # Medicaid
rhc$ca_meta      <- as.integer(rhc$ca == "Metastatic")  # metastatic cancer

# --- Additional dummies for t >= 2 expansion ---------------------------------
# Constructed here unconditionally; inclusion in the PS model is controlled by
# the fixed 52-covariate ps_covariates block in Chunk 3.
# income $25-50k (ref = under $25k)
rhc$income2      <- as.integer(rhc$income == "$25-$50k")
rhc$income3      <- as.integer(rhc$income == "> $50k")  # income > $50k
rhc$ins_care     <- as.integer(rhc$ninsclas == "Medicare")            # Medicare
# Medicare & Medicaid
rhc$ins_carecaid <- as.integer(rhc$ninsclas == "Medicare & Medicaid")
rhc$ca_yes       <- as.integer(rhc$ca == "Yes")  # non-metastatic cancer


# --- Chunk 3: Propensity score model and trimming ----------------------------
# Covariate set: Hirano & Imbens (2001) selection at t_prop = 2 (52 covariates).
# Matches H&I's preferred specification up to 5 well-justified exclusions:
#   cat1_lung (|t|=3.77), cat2_coma (|t|=3.40), cat2_lung (|t|=2.28),
#   trauma (|t|=3.61): prevalence <1% in at least one arm, causes
#   quasi-separation in propensity model refits on bootstrap subsamples.
#   wt0 (|t|=4.48): not present in the Vanderbilt CSV release.
# Same model specification for the initial fit and trimmed-cohort refit.

ps_covariates <- c(

  # ---- t >= 4 (33 covariates) ------------------------------------------------
  "ins_caid",                                                   # demographics
  "cat1_copd", "cat1_mosfsep", "cat1_coma", "cat1_cirr",       # cat1
  "cat2_mosfsep", "cat2_mosfmal",                               # cat2
  "resp", "card", "neuro", "gastr", "renal", "seps",           # admission dx
  "dnr1", "surv2md1", "aps1", "scoma1",                        # severity
  "wtkilo1", "meanbp1", "resp1", "hrt1", "pafi1", "paco21",    # vitals & labs
  "ph1", "hema1", "crea1", "alb1", "bili1",                    # labs (cont.)
  "cardiohx", "dementhx", "psychhx", "chrpulhx", "transhx",   # comorbidity

  # ---- 2 <= t < 4 (19 covariates) ----
  "age", "sex", "edu", "income2", "income3",  # demographics & SES
  "ins_care", "ins_carecaid",                                  # insurance
  "cat1_chf",                                                  # cat1
  "hema",                                                      # admission dx
  "das2d3pc",  # functional status
  "ca_yes", "ca_meta",                                         # cancer
  "wblc1", "sod1",                                             # labs
  "chfhx", "gibledhx", "malighx", "immunhx", "amihx"          # comorbidity
  # ---- end 2 <= t < 4 block --------------------------------------------------

)

ps_formula <- as.formula(paste("Z ~", paste(ps_covariates, collapse = " + ")))

ps_model_full <- glm(ps_formula, family = binomial, data = rhc)
e_hat_full    <- fitted(ps_model_full)   # PS for all 5735 patients
stopifnot(ps_model_full$converged, length(e_hat_full) == nrow(rhc))

# --- PS-based trimming [0.05, 0.95] ------------------------------------------
# Trimming defines the cohort once: the retained patients are the "full
# cohort" the hypothetical study is designed on. The propensity score is then
# re-estimated on that cohort, so every design input below (phi, a, b, tau,
# d1, d0) is a property of the cohort we claim to have, not of the untrimmed
# data. This also matches run_replicates, which refits the PS on each
# resampled trimmed cohort for the Est version. Do not re-trim.
in_support <- e_hat_full >= 0.05 & e_hat_full <= 0.95
n_trimmed  <- sum(!in_support)   # number of units removed (inspect this)

rhc   <- rhc[in_support, ]           # redefine as trimmed cohort
ps_model <- glm(ps_formula, family = binomial, data = rhc)
e_hat <- fitted(ps_model)            # re-estimated on the trimmed cohort
stopifnot(length(e_hat) == nrow(rhc))

# Standardize the trimmed cohort columns for analyze_replicate.
stopifnot(length(ps_covariates) == 52)
rhc$time <- rhc$time_end
rhc$delta <- rhc$delta_end
rhc$e <- e_hat
ref <- reference_ps(ps_model, rhc$Z)
r <- ref$r
phi <- ref$phi
dbar1 <- mean(rhc$delta[rhc$Z == 1])
dbar0 <- mean(rhc$delta[rhc$Z == 0])
base_rates <- event_rates(rhc$delta, rhc$Z, ref$weights$ATE)

# Chunk 4: Same observed cohort and Schoenfeld event rates for each estimand.
inputs_by_estimand <- list()
approximation <- list()
for (estimand in c("ATE", "ATO", "ATT")) {
  result <- tryCatch(
    observed_plan(ref, rhc$time, rhc$delta, estimand, "rhc", base_rates),
    error = function(e) stop("rhc_", estimand, ": ", conditionMessage(e))
  )
  x <- result$plan
  inputs_by_estimand[[estimand]] <- x
  if (5L %in% chunks) {
    w <- ref$weights[[estimand]]
    V <- unname(nrow(rhc) * result$fit["se"]^2)
    kappa1 <- 1 + var(w[rhc$Z == 1])
    kappa0 <- 1 + var(w[rhc$Z == 0])
    components <- c(kappa1 / (r * x$d1_plan), kappa0 / ((1 - r) * x$d0_plan))
    terms <- cox_variance_approximation(
      rhc$time, rhc$delta, rhc$Z, w, x$tau_plan, V, components
    )
    stopifnot(is.finite(V), V > 0, all(is.finite(unlist(terms))),
              terms$V_tilde > 0, terms$Delta >= 0)
    approximation[[estimand]] <- data.frame(
      sp_id = paste0("rhc_", estimand), estimand = estimand,
      n_total = nrow(rhc), t_dag = T_END, r = r, tau = x$tau_plan,
      d1 = x$d1_plan, d0 = x$d0_plan, kappa1_empirical = kappa1,
      kappa0_empirical = kappa0, V = V, as.data.frame(terms)
    )
  }
}

# Chunk 5: Crude rates are a descriptive sensitivity check only.
if (5L %in% chunks) {
  comparison <- list()
  for (estimand in names(inputs_by_estimand)) {
    x <- inputs_by_estimand[[estimand]]
    ns <- obs_sample_sizes(x, estimand)
    raw <- x
    raw$d1_plan <- raw$d1_base <- dbar1
    raw$d0_plan <- raw$d0_base <- dbar0
    ns_raw <- obs_sample_sizes(obs_variances(raw, estimand), estimand)
    comparison[[estimand]] <- data.frame(
      sp_id = paste0("rhc_", estimand), estimand = estimand,
      d1_standardized = x$d1_plan, d0_standardized = x$d0_plan,
      d1_base = x$d1_base, d0_base = x$d0_base,
      d1_observed = dbar1, d0_observed = dbar0,
      N_prop_standardized = unname(ns["N_prop"]),
      N_prop_observed = unname(ns_raw["N_prop"]),
      N_hl_standardized = unname(ns["N_hl"]),
      N_hl_observed = unname(ns_raw["N_hl"]),
      N_kish_standardized = unname(ns["N_kish"]),
      N_kish_observed = unname(ns_raw["N_kish"])
    )
    row <- data.frame(
      sp_id = paste0("rhc_", estimand), cohort = "rhc",
      endpoint = "death", design = "obs", estimand = estimand, r = r,
      n_total = nrow(rhc), n_treated = sum(rhc$Z),
      n_control = sum(rhc$Z == 0), t_dag = T_END,
      tau = x$tau_plan, hr = exp(x$tau_plan), d1 = x$d1_plan, d0 = x$d0_plan,
      dbar1 = dbar1, dbar0 = dbar0, F0_tdag = NA_real_, p_lost = NA_real_,
      phi = phi, a = ref$a, b = ref$b, kappa1_beta = x$kappa1_plan,
      kappa0_beta = x$kappa0_plan, x,
      N_schoen = NA_real_, N_freed = NA_real_, N_hl = NA_real_
    )
    for (nm in names(ns)) row[[nm]] <- ns[[nm]]
    stopifnot(!any(c("N_schoen", "N_freed") %in% names(ns)))
    old <- read_csv_if_exists(cohort_file, SCHEMA_COHORTS)
    idx <- match(row$sp_id, old$sp_id)
    if (!is.na(idx) && !isTRUE(all.equal(
      old[idx, names(row)], row, check.attributes = FALSE, tolerance = 1e-12
    ))) invalidate_runs(row$sp_id, "rhc")
    upsert_csv_rows(row, cohort_file, "sp_id", SCHEMA_COHORTS)
  }
  write_csv_atomic(do.call(rbind, comparison),
                   "results/rhc/event_rate_comparison.csv")
  write_csv_atomic(do.call(rbind, approximation),
                   "results/rhc/approximation_terms.csv")
}

# Chunk 6: Persist run metadata for inspection.
if (6L %in% chunks) {
  pops <- read_csv_if_exists(cohort_file, SCHEMA_COHORTS)
  for (i in seq_len(nrow(pops))) {
    x <- as.list(pops[i, ])
    for (formula in obs_methods(x$estimand)) {
      run <- data.frame(
        run_id = make_run_id(x$sp_id, formula), sp_id = x$sp_id,
        study = "rhc", design = "obs", estimand = x$estimand,
        r = r, formula = formula,
        N = x[[paste0("N_", formula)]], B = B_REP, tau_target = x$tau,
        tau_sign = 1, pair_sp_id = NA_character_
      )
      upsert_csv_rows(run, run_file, "run_id", SCHEMA_RUNS)
    }
  }
}

# Chunk 7: Compare refitted PS with the fixed cohort PS, without retrimming.
if (7L %in% chunks) {
  if (!file.exists(benchmark_path())) {
    stop("Run code/benchmark.R and inspect its timing projection first")
  }
  runs <- read_csv_if_exists(run_file, SCHEMA_RUNS)
  for (i in seq_len(nrow(runs))) {
    invisible(run_replicates(rhc, runs[i, , drop = FALSE], ps_formula, n_cores))
  }
}

# Chunk 8: Collect empirical power, coverage and fitting diagnostics.
if (8L %in% chunks) {
  runs <- read_csv_if_exists(run_file, SCHEMA_RUNS)
  collect_run_summaries(runs,
                        read_csv_if_exists(cohort_file, SCHEMA_COHORTS),
                        "rhc", compare = TRUE)
}

# Chunk 9: Inspect the persisted estimand-specific cohort inputs.
if (9L %in% chunks) {
  out <- read_csv_if_exists(cohort_file, SCHEMA_COHORTS)
  print(out, row.names = FALSE)
}
