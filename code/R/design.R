# Experiment settings and reporting grids. Source after R/utils.R.

SCENARIOS_ALL <- data.frame(
  scenario = c("centre", "hr08", "loss20", "rho25", "r2rho25", "ao5rev"),
  hr = c(0.6, 0.8, 0.6, 0.6, 0.6, 0.6),
  p0 = c(0.10, 0.10, 0.20, 0.10, 0.10, 0.10),
  p1 = c(0.30, 0.30, 0.20, 0.30, 0.30, 0.30),
  R2 = c(0.50, 0.50, 0.50, 0.50, 0.25, 0.50),
  rho = c(0.50, 0.50, 0.50, 0.25, 0.25, 0.50),
  ps_link = c("logit", "logit", "logit", "logit", "logit", "aorev"),
  ps_lambda = c(1, 1, 1, 1, 1, 5),
  null = c(TRUE, FALSE, FALSE, TRUE, TRUE, TRUE)
)
SCENARIOS_OBS <- SCENARIOS_ALL
SCENARIOS_RCT <- SCENARIOS_ALL[
  SCENARIOS_ALL$scenario %in% c("centre", "loss20"),
]
R_GRID <- c(1/3, 1/2, 2/3)
PHI_GRID <- seq(0.95, 0.65, -0.05)
HR_GRID_RCT <- seq(0.4, 0.9, 0.1)
HR_REPORTED <- c(0.4, 0.6, 0.8)
SCENARIO_FACTOR_GROUPS <- list(
  hr = "hr", loss = c("p0", "p1"), outcome = c("R2", "rho"),
  link = c("ps_link", "ps_lambda")
)

#' Check that each spoke changes exactly one design factor group
#' @param scenarios Data frame with the SCENARIOS_ALL columns.
#' @return Invisibly TRUE, or stops if the centre or any spoke is invalid.
check_spoke_structure <- function(scenarios) {
  factors <- unlist(SCENARIO_FACTOR_GROUPS, use.names = FALSE)
  stopifnot(nrow(scenarios) > 0, scenarios$scenario[1] == "centre",
            all(grepl("^[a-z0-9]+$", scenarios$scenario)),
            !anyDuplicated(scenarios$scenario),
            !anyNA(scenarios[factors]))
  for (i in seq_len(nrow(scenarios))[-1]) {
    changed <- vapply(SCENARIO_FACTOR_GROUPS, function(fields) {
      any(scenarios[i, fields] != scenarios[1, fields])
    }, logical(1))
    if (sum(changed) != 1L) {
      stop("Scenario must change one factor group: ", scenarios$scenario[i])
    }
  }
  invisible(TRUE)
}

#' Expand and validate a synthetic study's setting grid
#' @param study Character scalar rct or obs.
#' @return Data frame of SETTING_COLUMNS excluding sp_id, with one row per
#'   alternative or null superpopulation.
build_settings_grid <- function(study) {
  stopifnot(study %in% c("rct", "obs"))
  scenarios <- if (study == "rct") SCENARIOS_RCT else SCENARIOS_OBS
  check_spoke_structure(scenarios)
  obs <- study == "obs"
  skeleton <- expand.grid(
    scenario = scenarios$scenario, r = R_GRID,
    phi = if (obs) PHI_GRID else 1,
    estimand = if (obs) c("ATE", "ATO", "ATT") else "RCT",
    stringsAsFactors = FALSE
  )
  cells_per_scenario <- nrow(skeleton) / nrow(scenarios)
  factors <- setdiff(unlist(SCENARIO_FACTOR_GROUPS, use.names = FALSE), "hr")
  if (obs) {
    alternatives <- merge(skeleton, scenarios, by = "scenario")
    stopifnot(all(alternatives$hr ==
                    scenarios$hr[match(alternatives$scenario,
                                       scenarios$scenario)]))
  } else {
    skeleton <- merge(skeleton, data.frame(hr = HR_GRID_RCT), by = NULL)
    alternatives <- merge(skeleton, scenarios[setdiff(names(scenarios), "hr")],
                          by = "scenario")
    stopifnot(all(alternatives$hr %in% HR_GRID_RCT))
  }
  null <- unique(alternatives[alternatives$null,
                              setdiff(names(alternatives), "hr")])
  null$hr <- rep(1, nrow(null))
  grid <- rbind(alternatives, null[names(alternatives)])
  effects <- if (obs) 1L else length(HR_GRID_RCT)
  expected <- cells_per_scenario * (nrow(scenarios) * effects +
                                      sum(scenarios$null))
  matched <- match(grid$scenario, scenarios$scenario)
  stopifnot(nrow(grid) == expected,
            all(grid[factors] == scenarios[matched, factors]))
  grid$design <- study
  grid$gamma <- GAMMA_FIXED
  grid[setdiff(SETTING_COLUMNS, "sp_id")]
}

#' Map a results study to its publication table folder
#' @param study Character scalar rct, obs, colon or rhc.
#' @return Character table group rct, obs or realdata.
table_group <- function(study) {
  switch(study, rct = "rct", obs = "obs", colon = "realdata",
         rhc = "realdata", stop("Unknown study: ", study))
}
