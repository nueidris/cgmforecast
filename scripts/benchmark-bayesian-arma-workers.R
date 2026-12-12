worker_grid <- c(8L, 12L, 16L, 18L, 20L)

read_meminfo_kib <- function() {
  lines <- readLines("/proc/meminfo", warn = FALSE)
  pick <- function(key) {
    hit <- grep(paste0("^", key, ":"), lines, value = TRUE)
    if (!length(hit)) {
      return(NA_real_)
    }
    as.numeric(sub(".*:\\s*([0-9]+).*", "\\1", hit[1L]))
  }
  total <- pick("MemTotal")
  avail <- pick("MemAvailable")
  swap_tot <- pick("SwapTotal")
  swap_free <- pick("SwapFree")
  c(
    mem_total_gib = total / (1024 * 1024),
    mem_used_gib = (total - avail) / (1024 * 1024),
    mem_available_gib = avail / (1024 * 1024),
    swap_used_mib = (swap_tot - swap_free) / 1024
  )
}

process_tree_memory <- function(root_pid) {
  out <- suppressWarnings(system2(
    "ps",
    c("-eo", "pid=,ppid=,rss=,args="),
    stdout = TRUE,
    stderr = FALSE
  ))
  if (!length(out)) {
    return(list(rss_gib = NA_real_, daemon_count = 0L))
  }
  lines <- trimws(out)
  m <- regexec("^([0-9]+)\\s+([0-9]+)\\s+([0-9]+)\\s+(.*)$", lines)
  parts <- regmatches(lines, m)
  parts <- parts[lengths(parts) == 5L]
  if (!length(parts)) {
    return(list(rss_gib = NA_real_, daemon_count = 0L))
  }
  pid <- purrr::map_int(parts, \(x) as.integer(x[2L]))
  ppid <- purrr::map_int(parts, \(x) as.integer(x[3L]))
  rss <- purrr::map_dbl(parts, \(x) as.numeric(x[4L]))
  args <- purrr::map_chr(parts, \(x) x[5L])

  keep <- integer()
  frontier <- as.integer(root_pid)
  while (length(frontier)) {
    keep <- union(keep, frontier)
    children <- pid[ppid %in% frontier]
    frontier <- setdiff(children, keep)
  }
  is_daemon <- grepl("mirai::daemon\\(", args)
  keep <- union(keep, pid[is_daemon])
  list(
    rss_gib = sum(rss[pid %in% keep], na.rm = TRUE) / (1024 * 1024),
    daemon_count = as.integer(sum(is_daemon))
  )
}

pkgload::load_all(".", quiet = TRUE)
bundle_file <- tempfile("bayesian-arma-profile-bundle-", fileext = ".rds")
on.exit(unlink(bundle_file), add = TRUE)

frozen <- targets::tar_read(replacebg_replication_frozen)
repl_cfg <- targets::tar_read(replacebg_replication_config)
settings <- yaml::read_yaml("configs/replacebg-bayesian-arma.yml")
dir.create(settings$output_dir, recursive = TRUE, showWarnings = FALSE)
stan_cache <- file.path(settings$output_dir, "stan-cache")
stan_model_path <- compile_bayesian_arma_stan_model(cache_dir = stan_cache)
cfg <- validate_bayesian_arma_settings(settings)

prepared <- prepare_gaussian_lfo(
  data = frozen$full$data,
  max_order = max(repl_cfg$orders),
  block_steps = 72L,
  insulin_history_steps = repl_cfg$insulin_history_steps,
  stride_steps = repl_cfg$stride_steps,
  bolus_spline = TRUE
)
ctx <- prepare_lfo_innovation_context(prepared, max(cfg$ma_orders))
all_specs <- build_bayesian_arma_specifications(
  ar_orders = cfg$ar_orders,
  ma_orders = cfg$ma_orders,
  transformations = cfg$transformations,
  bolus_spline = cfg$bolus_spline
)

saveRDS(
  list(
    context = ctx,
    cfg = cfg,
    stan_model_path = stan_model_path,
    specs_ranked = all_specs
  ),
  bundle_file,
  compress = FALSE
)
rm(frozen, repl_cfg, prepared, ctx, all_specs)
invisible(gc(FALSE))

runner_code <- '
args <- commandArgs(trailingOnly = TRUE)
bundle_path <- args[1]
w <- as.integer(args[2])
out_path <- args[3]
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
b <- readRDS(bundle_path)
jobs <- purrr::map(seq_len(w), function(idx) b$specs_ranked[idx, , drop = FALSE])
shared_ctx <- list(
  design = b$context$design,
  segment = b$context$segment,
  stage = b$context$stages[[length(b$context$stages)]],
  history = b$context$history,
  targets = b$context$targets,
  horizons = b$context$horizons,
  innovation_rows = b$context$innovation_rows,
  cfg = b$cfg,
  stan_model_path = b$stan_model_path
)

worker_fn <- function(spec) {
  ctx <- get("shared_ctx", envir = globalenv(), inherits = FALSE)
  cfg <- ctx$cfg
  st <- ctx$stage
  d <- ctx$design
  p <- as.integer(spec$order)
  q <- as.integer(spec$ma_order)
  bolus <- isTRUE(spec$bolus_spline)
  trans <- spec$transformation
  scale <- if (trans == "softplus") 55 else NULL
  train_rows <- which(st$train)
  stage_design_rows <- which(d$tranche == st$number)

  lags_all <- if (p > 0L) d$lags[, seq_len(p), drop = FALSE] else matrix(numeric(), length(d$response), 0L)
  xreg_all <- if (bolus) d$xreg else NULL
  resp_tr <- cgmforecast::transform_glucose(d$response, trans, scale)
  lags_tr <- if (p > 0L) cgmforecast::transform_glucose(lags_all, trans, scale) else lags_all

  fit <- cgmforecast::fit_bayesian_arma_stan(
    response = resp_tr[train_rows],
    lags = lags_tr[train_rows, , drop = FALSE],
    segment = ctx$segment[train_rows],
    xreg = if (!is.null(xreg_all)) xreg_all[train_rows, , drop = FALSE],
    q = q,
    prior = cfg$prior,
    stan_model_path = ctx$stan_model_path,
    chains = 4L,
    warmup = 150L,
    iter = 350L,
    metric = cfg$stan$metric,
    seed = as.integer(cfg$seed) + p * 17L + q,
    cores = 1L
  )
  tail_fit <- cgmforecast:::filter_arma_draws_segments(
    response = resp_tr,
    lags = lags_tr,
    xreg = xreg_all,
    segment = ctx$segment,
    rows = train_rows,
    draws = fit$draws,
    q = q,
    init_tail = NULL,
    keep_values = FALSE,
    particle_chunk = cfg$particle_chunk
  )
  rows <- st$rows
  lookup <- ctx$innovation_rows[rows, seq_len(q), drop = FALSE]
  innov <- cgmforecast:::extract_stage_arma_innovations(
    response = resp_tr,
    lags = lags_tr,
    xreg = xreg_all,
    segment = ctx$segment,
    stage_design_rows = stage_design_rows,
    lookup = lookup,
    draws = fit$draws,
    q = q,
    train_tail = tail_fit$tail,
    particle_chunk = cfg$particle_chunk
  )
  n_h <- length(ctx$horizons)
  target_rows <- as.vector(t(outer((rows - 1L) * n_h, seq_len(n_h), "+")))
  actual <- matrix(ctx$targets$target_glucose_mg_dl[target_rows], nrow = length(rows), byrow = TRUE)
  fc <- cgmforecast::forecast_weighted_gaussian_arma(
    draws = fit$draws,
    history = if (p > 0L) ctx$history[rows, seq_len(p), drop = FALSE] else matrix(numeric(), length(rows), 0L),
    innovation_history = innov,
    horizons = ctx$horizons,
    future_xreg = if (bolus) st$scenario else NULL,
    observed = actual,
    transformation = trans,
    scale = scale,
    batch_size = cfg$batch_size
  )
  mem <- cgmforecast:::process_memory_mib()
  list(peak_rss_mib = unname(mem["peak_rss_mib"]), ok = !isTRUE(fc$divergent))
}
utils::removeSource(worker_fn)
environment(worker_fn) <- baseenv()

libs <- .libPaths()
pkg_path <- normalizePath(".", mustWork = TRUE)
compute <- basename(tempfile("arma-prof-"))
elapsed <- unname(system.time({
  res <- with(mirai::daemons(w, dispatcher = TRUE, .compute = compute), {
    mirai::everywhere(
      {
        .libPaths(libs)
        Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
        pkgload::load_all(pkg_path, quiet = TRUE)
        data.table::setDTthreads(1L)
        invisible(TRUE)
      },
      libs = libs,
      pkg_path = pkg_path,
      shared_ctx = shared_ctx,
      .min = w,
      .compute = compute
    )[]
    mirai::mirai_map(jobs, worker_fn, .compute = compute)[mirai::.stop]
  })
})[["elapsed"]])

saveRDS(
  list(
    n_jobs = length(jobs),
    wall_seconds = elapsed,
    max_worker_peak_rss_mib = max(purrr::map_dbl(res, "peak_rss_mib"), na.rm = TRUE)
  ),
  out_path
)
'
runner_script <- tempfile("bayesian-arma-trial-", fileext = ".R")
on.exit(unlink(runner_script), add = TRUE)
writeLines(runner_code, runner_script)

results <- vector("list", length(worker_grid))
for (i in seq_along(worker_grid)) {
  w <- worker_grid[i]
  trial_out <- tempfile("trial-arma-timing-", fileext = ".rds")
  mem0 <- read_meminfo_kib()
  t0 <- proc.time()[["elapsed"]]
  proc <- processx::process$new(
    command = file.path(R.home("bin"), "Rscript"),
    args = c(runner_script, bundle_file, as.character(w), trial_out),
    stdout = "|",
    stderr = "|"
  )
  on.exit(
    if (proc$is_alive()) suppressWarnings(proc$kill()),
    add = TRUE
  )
  peak_tree_rss <- 0
  peak_daemon_count <- 0L
  peak_host_used <- mem0[["mem_used_gib"]]
  min_avail <- mem0[["mem_available_gib"]]
  peak_swap <- mem0[["swap_used_mib"]]
  while (proc$is_alive()) {
    mi <- read_meminfo_kib()
    pm <- process_tree_memory(proc$get_pid())
    if (is.finite(pm$rss_gib)) {
      peak_tree_rss <- max(peak_tree_rss, pm$rss_gib)
    }
    peak_daemon_count <- max(peak_daemon_count, pm$daemon_count)
    peak_host_used <- max(peak_host_used, mi[["mem_used_gib"]])
    min_avail <- min(min_avail, mi[["mem_available_gib"]])
    peak_swap <- max(peak_swap, mi[["swap_used_mib"]])
    Sys.sleep(0.25)
  }
  wall <- proc.time()[["elapsed"]] - t0
  status <- proc$get_exit_status()
  if (!identical(status, 0L)) {
    cat(proc$read_all_error(), "\n")
    stop("Worker benchmark failed at workers = ", w, " (exit ", status, ")")
  }
  timing <- readRDS(trial_out)
  unlink(trial_out)
  swap_delta <- peak_swap - mem0[["swap_used_mib"]]
  results[[i]] <- data.frame(
    workers = w,
    peak_daemon_count = peak_daemon_count,
    n_jobs = timing$n_jobs,
    elapsed_seconds = timing$wall_seconds,
    subprocess_wall_seconds = wall,
    jobs_per_minute = 60 * timing$n_jobs / timing$wall_seconds,
    peak_tree_rss_gib = peak_tree_rss,
    max_worker_peak_rss_mib = timing$max_worker_peak_rss_mib,
    peak_host_mem_used_gib = peak_host_used,
    min_mem_available_gib = min_avail,
    baseline_swap_used_mib = mem0[["swap_used_mib"]],
    peak_swap_used_mib = peak_swap,
    peak_swap_delta_mib = swap_delta,
    safe_no_swap = (swap_delta <= 16) && (min_avail >= 4.0),
    stringsAsFactors = FALSE
  )
  cat(
    sprintf(
      paste0(
        "workers=%2d (daemons=%2d) | jobs=%2d | wall=%.2fs | jobs/min=%.2f | ",
        "tree_rss=%.2f GiB | worker_peak=%.0f MiB | min_avail=%.2f GiB | swap_delta=%.1f MiB | safe=%s\n"
      ),
      w,
      peak_daemon_count,
      timing$n_jobs,
      timing$wall_seconds,
      results[[i]]$jobs_per_minute,
      peak_tree_rss,
      timing$max_worker_peak_rss_mib,
      min_avail,
      swap_delta,
      results[[i]]$safe_no_swap
    )
  )
  utils::flush.console()
}

prof <- as.data.frame(data.table::rbindlist(results))
prof$recommended <- FALSE
safe_idx <- which(prof$safe_no_swap)
if (length(safe_idx)) {
  best_idx <- safe_idx[which.max(prof$jobs_per_minute[safe_idx])]
  prof$recommended[best_idx] <- TRUE
}
out_csv <- file.path(settings$output_dir, "worker_memory_profile.csv")
data.table::fwrite(prof, out_csv)
print(prof)
