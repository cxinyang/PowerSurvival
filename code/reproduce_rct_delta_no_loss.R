# Reproduce Appendix A.3.5, page 32, by numerical integration.
# Run with Rscript code/reproduce_rct_delta_no_loss.R.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
script <- gsub("~+~", " ", script, fixed = TRUE)
root <- normalizePath(file.path(dirname(normalizePath(script)), ".."))

delta_no_loss <- function(r, hr, d0) {
  gamma <- 1 - d0
  d1 <- 1 - gamma^hr
  # u is the control survival probability. Event densities in u are
  # 1 and hr * u^(hr - 1), integrated from gamma to 1.
  risk_share <- function(u) {
    treated <- r * hr * u^(hr - 1)
    treated / (treated + 1 - r)
  }
  arm_delta <- vapply(1:0, function(z) {
    density <- function(u) hr^z * u^(hr^z - 1)
    mass <- c(d0, d1)[z + 1L]
    average <- integrate(function(u) risk_share(u) * density(u),
                         gamma, 1, rel.tol = 1e-11)$value / mass
    variance <- integrate(function(u) (risk_share(u) - average)^2 * density(u),
                          gamma, 1, rel.tol = 1e-11)$value / mass
    variance / (z - average)^2
  }, numeric(1))
  components <- 1 / c(r * d1, (1 - r) * d0)
  delta <- weighted.mean(arm_delta, components)
  pi_end <- range(risk_share(c(gamma, 1)))
  lower <- pi_end[1]
  upper <- pi_end[2]
  arm_bounds <- diff(pi_end)^2 /
    (4 * c((1 - lower) * (1 - upper), lower * upper))
  bound <- weighted.mean(arm_bounds, components)
  stopifnot(delta >= 0, delta <= bound + 1e-12)
  100 * c(value = delta / (1 + delta), bound = bound / (1 + bound))
}

allocations <- c(1/3, 1/2, 2/3)
allocation_labels <- c("1/3", "1/2", "2/3")
hazard_ratios <- c(0.4, 0.6, 0.8, 1.5, 2)
event_rates <- c(0.2, 0.5, 0.8)
lines <- c(
  r"(\begin{table}[ht])",
  r"(    \centering)",
  r"(    \small)",
  r"(    \setlength{\tabcolsep}{3pt})",
  r"(    \renewcommand{\arraystretch}{0.96})",
  r"(    \caption{Percentage underestimation of the asymptotic variance from omitting $\Delta$ in randomized trials without loss to follow-up. Entries are $\Delta/(1+\Delta)$ expressed as percentages (\%), with the upper bound from Proposition~1 in parentheses.})",
  r"(    \label{tabapp:rct_delta_no_loss})",
  r"(    \begin{tabular}{@{}cccc@{}})",
  r"(    \toprule)",
  r"(    \multirow{2}{*}{\shortstack[c]{Marginal \\ hazard ratio}} & \multicolumn{3}{c}{Control event probability $d_0$} \\)",
  r"(    \cmidrule(lr){2-4})",
  r"(     & \makebox[0.15\textwidth][c]{0.2} & \makebox[0.15\textwidth][c]{0.5} & \makebox[0.15\textwidth][c]{0.8} \\)"
)
for (i in seq_along(allocations)) {
  lines <- c(lines, r"(    \midrule)", sprintf(
    r"(    \multicolumn{4}{c}{\textit{Treatment proportion $= %s$}} \\)",
    allocation_labels[i]
  ))
  for (hr in hazard_ratios) {
    cells <- vapply(event_rates, function(d0) {
      result <- delta_no_loss(allocations[i], hr, d0)
      sprintf("%.2f (%.2f)", result["value"], result["bound"])
    }, character(1))
    lines <- c(lines, paste0("    ", paste(c(format(hr, trim = TRUE), cells),
                                          collapse = " & "), r"( \\)"))
  }
}
lines <- c(lines, r"(    \bottomrule)", r"(    \end{tabular})", r"(\end{table})")
out <- file.path(root, "results", "tables", "rct", "rct_delta_no_loss.tex")
temp <- tempfile(tmpdir = dirname(out))
writeLines(lines, temp)
stopifnot(file.rename(temp, out))
message("Saved ", out)
