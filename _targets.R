# Track local function bodies and their dependencies, including package sources.
targets::tar_source("R")
targets::tar_source("pipelines")
targets::tar_option_set(packages = "data.table", seed = 20261211L)
c(
  smoke_targets(),
  audit_targets(),
  azt1d_targets(),
  replacebg_targets(),
  dclp3_targets(),
  classical_targets(),
  spline_arx_targets(),
  replacebg_pilot_targets(),
  replacebg_replication_targets(),
  replacebg_arma_targets(),
  replacebg_garma_targets(),
  replacebg_setar_targets(),
  replacebg_bayesian_ar_targets(),
  replacebg_bayesian_arma_targets(),
  replacebg_bayesian_setar_targets(),
  replacebg_psis_smc_targets()
)
