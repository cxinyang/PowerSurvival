# Compare prognostic strength on the main observational grid.
# Run with Rscript code/check_prognostic_strength.R.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
script <- gsub("~+~", " ", script, fixed = TRUE)
code_dir <- dirname(normalizePath(script))
root <- normalizePath(file.path(code_dir, ".."))
source(file.path(code_dir, "R/utils.R"))
source(file.path(code_dir, "R/design.R"))
source(file.path(code_dir, "R/dgp.R"))
source(file.path(code_dir, "R/evaluate.R"))

estimands <- c("ATE", "ATT", "ATO")
allocations <- R_GRID[1:2]
strengths <- c(0.75, 0.90)
centre <- SCENARIOS_OBS[SCENARIOS_OBS$scenario == "centre", ]
obs_dir <- file.path(root, "results", "obs")
saved <- read_csv_if_exists(file.path(obs_dir, "superpops.csv"),
                           SCHEMA_SUPERPOPS)
reference <- saved[saved$scenario == centre$scenario &
                     saved$hr == centre$hr &
                     round(saved$r, 3) %in% round(allocations, 3), ]
stopifnot(nrow(reference) == length(allocations) * length(PHI_GRID) *
            length(estimands), all(reference$R2 == centre$R2),
          all(reference$rho == centre$rho))
calibrations <- read_csv_if_exists(file.path(obs_dir, "ps_models.csv"),
                                  SCHEMA_PS_MODELS)
base <- readRDS(file.path(root, base_draws_path()))
stopifnot(length(base$Xe) == M_SUPER)
jobs <- expand.grid(i = seq_len(nrow(reference)), strength = strengths)
cores <- as.integer(Sys.getenv("SIM_N_CORES", "4"))
stopifnot(length(cores) == 1L, is.finite(cores), cores > 0L)

build_diagnostics <- function(j) {
  job <- jobs[j, ]
  ref <- reference[job$i, ]
  s <- as.list(ref[SETTING_COLUMNS])
  s$scenario <- sprintf("prognosis%02d", round(100 * job$strength))
  s$R2 <- s$rho <- job$strength
  s$sp_id <- make_superpop_id(s)
  ps_row <- match(ref$ps_id, calibrations$ps_id)
  stopifnot(!is.na(ps_row))
  ps <- as.list(calibrations[ps_row, c("omega0", "omega1", "ps_id",
                                      "ps_link", "ps_lambda")])
  truth <- compute_superpop_truth(build_superpop(base, s, ps), s)
  check_superpop_targets(truth)
  unchanged <- c("phi_real", "r_real", "kappa1_true", "kappa0_true")
  stopifnot(isTRUE(all.equal(truth[unchanged], ref[unchanged],
                            tolerance = 1e-12, check.attributes = FALSE)))
  message("Validated ", s$sp_id)
  truth
}

message("Building ", nrow(jobs), " superpopulations with ", cores, " workers")
fits <- parallel::mclapply(seq_len(nrow(jobs)), build_diagnostics,
                           mc.cores = cores, mc.set.seed = FALSE)
failed <- vapply(fits, function(x) !is.data.frame(x), logical(1))
if (any(failed)) {
  stop("Superpopulation jobs failed: ", paste(which(failed), collapse = ", "),
       call. = FALSE)
}
columns <- c("scenario", "estimand", "r", "phi", "hr", "R2", "rho",
             "Delta", "eps", "eps_ratio")
diagnostics <- rbind(reference[columns], do.call(rbind, fits)[columns])
stopifnot(all(is.finite(diagnostics$Delta)),
          all(is.finite(diagnostics$eps_ratio)))

lines <- c(
  r"(\begin{table}[p])",
  r"(    \centering)",
  r"(    \small)",
  r"(    \setlength{\tabcolsep}{3pt})",
  r"(    \renewcommand{\arraystretch}{0.81})",
  r"(    \caption{Superpopulation values of $\Delta$ and $|\epsilon|/(V-\epsilon)$ for ATE, ATT, and ATO as $R^2$ and $\rho$ increase together. All other settings follow the main observational design. Entries for both terms are percentages (\%).})",
  r"(    \label{tabapp:obs_prognostic_strength})",
  r"(    \footnotesize)",
  r"(    \begin{tabular*}{0.9\textwidth}{@{\extracolsep{\fill}}ccccccc@{}})",
  r"(    \toprule)",
  r"(    \multirow{2}{*}{$\phi$} & \multicolumn{2}{c}{ATE} & \multicolumn{2}{c}{ATT} & \multicolumn{2}{c}{ATO} \\)",
  r"(    \cmidrule(lr){2-3} \cmidrule(lr){4-5} \cmidrule(lr){6-7})",
  r"(     & $\Delta$ & $|\epsilon|/(V-\epsilon)$ & $\Delta$ & $|\epsilon|/(V-\epsilon)$ & $\Delta$ & $|\epsilon|/(V-\epsilon)$ \\)"
)
for (strength in c(centre$R2, strengths)) {
  lines <- c(lines, r"(    \midrule)",
             sprintf(r"(    \multicolumn{7}{c}{\textit{$R^2=\rho=%.2f$}} \\)",
                     strength))
  for (i in seq_along(allocations)) {
    r <- allocations[i]
    lines <- c(lines, sprintf(
      r"(    \multicolumn{7}{c}{\textit{Treatment proportion $= %s$}} \\)",
      c("1/3", "1/2")[i]
    ))
    for (phi in PHI_GRID) {
      cell <- diagnostics[diagnostics$R2 == strength &
                            abs(diagnostics$r - r) < 1e-12 &
                            abs(diagnostics$phi - phi) < 1e-12, ]
      stopifnot(nrow(cell) == 3L, setequal(cell$estimand, estimands))
      cell <- cell[match(estimands, cell$estimand), ]
      values <- sprintf("%.2f", 100 * c(rbind(cell$Delta, cell$eps_ratio)))
      lines <- c(lines, paste0("    ", paste(c(sprintf("%.2f", phi), values),
                                             collapse = " & "), r"( \\)"))
    }
  }
}
lines <- c(lines, r"(    \bottomrule)", r"(    \end{tabular*})", r"(\end{table})")
path <- file.path(root, "results", "tables", "obs",
                  "obs_prognostic_strength.tex")
temp <- tempfile(tmpdir = dirname(path))
writeLines(lines, temp)
stopifnot(file.rename(temp, path))
message("Saved ", path)
