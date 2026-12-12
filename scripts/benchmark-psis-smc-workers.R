worker_grid <- c(4L, 8L, 12L, 16L, 18L, 20L)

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

bundle_file <- tempfile("psis-smc-profile-bundle-", fileext = ".rds")
on.exit(unlink(bundle_file), add = TRUE)

frozen <- targets::tar_read(replacebg_replication_frozen)
repl_cfg <- targets::tar_read(replacebg_replication_config)
settings <- yaml::read_yaml("configs/replacebg-psis-smc.yml")
settings$orders <- c(1L, 4L, 8L, 12L)
settings$seeds <- c(20260501L)
settings$reference_draws <- 2048L
dir.create(settings$output_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(
  list(frozen = frozen, replication = repl_cfg, settings = settings),
  bundle_file,
  compress = FALSE
)
rm(frozen, repl_cfg)
gc(FALSE)

runner_code <- '
args <- commandArgs(trailingOnly = TRUE)
bundle_path <- args[1]
w <- as.integer(args[2])
out_path <- args[3]
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
b <- readRDS(bundle_path)
res <- evaluate_psis_smc_lfo(
  data = b$frozen$full$data,
  settings = b$settings,
  replication = b$replication,
  workers = w
)
saveRDS(res$timing, out_path)
'
runner_script <- tempfile("psis-smc-trial-", fileext = ".R")
on.exit(unlink(runner_script), add = TRUE)
writeLines(runner_code, runner_script)

results <- vector("list", length(worker_grid))
for (i in seq_along(worker_grid)) {
  w <- worker_grid[i]
  trial_out <- tempfile("trial-timing-", fileext = ".rds")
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
        "workers=%2d (daemons=%2d) | wall=%.2fs | jobs/min=%.1f | ",
        "tree_rss=%.2f GiB | min_avail=%.2f GiB | swap_delta=%.1f MiB | safe=%s\n"
      ),
      w,
      peak_daemon_count,
      timing$wall_seconds,
      results[[i]]$jobs_per_minute,
      peak_tree_rss,
      min_avail,
      swap_delta,
      results[[i]]$safe_no_swap
    )
  )
  utils::flush.console()
}

prof <- as.data.frame(data.table::rbindlist(results))
prof$speedup_vs_first <- prof$elapsed_seconds[1L] / prof$elapsed_seconds
prof$recommended <- FALSE
safe_idx <- which(prof$safe_no_swap)
if (length(safe_idx)) {
  best_idx <- safe_idx[which.max(prof$jobs_per_minute[safe_idx])]
  prof$recommended[best_idx] <- TRUE
}
out_csv <- file.path(settings$output_dir, "worker_memory_profile.csv")
data.table::fwrite(prof, out_csv)
print(prof)
