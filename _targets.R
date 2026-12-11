# Track local function bodies and their dependencies, including package sources.
targets::tar_source("R")
targets::tar_source("pipelines")
targets::tar_option_set(packages = "data.table", seed = 20261211L)
c(smoke_targets(), audit_targets(), azt1d_targets(), classical_targets())
