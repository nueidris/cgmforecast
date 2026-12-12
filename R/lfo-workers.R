map_lfo_configurations <- function(
  specifications,
  context,
  workers,
  evaluator = "evaluate_lfo_configuration"
) {
  jobs <- lapply(seq_len(nrow(specifications)), function(i) specifications[i, ])
  if (workers == 1L) {
    return(lapply(jobs, get(evaluator, mode = "function"), context = context))
  }
  if (!requireNamespace("mirai", quietly = TRUE)) {
    stop("Parallel LFO requires mirai. Restore the project dependencies.")
  }

  # The installed package and targets' source-mode pipeline both use this map.
  code <- environment(evaluate_lfo_configuration)
  path <- if (isNamespace(code)) getNamespaceInfo(code, "path") else getwd()
  project <- if (file.exists(file.path(path, "R", "lfo-gaussian.R"))) {
    normalizePath(path, mustWork = TRUE)
  }
  if (!is.null(project) && !requireNamespace("pkgload", quietly = TRUE)) {
    stop("Parallel LFO from a source checkout requires pkgload.")
  }
  compute <- basename(tempfile("cgm-lfo-"))
  on.exit(mirai::daemons(0L, .compute = compute), add = TRUE)
  mirai::daemons(workers, .compute = compute)
  lib_paths <- .libPaths()
  prepared <- mirai::everywhere(
    {
      .libPaths(lib_paths)
      if (!is.null(project)) {
        pkgload::load_all(project, quiet = TRUE)
      }
      data.table::setDTthreads(1L)
      invisible(TRUE)
    },
    project = project,
    lib_paths = lib_paths,
    shared_context = context,
    configuration_evaluator = evaluator,
    .min = workers,
    .compute = compute
  )
  check_lfo_worker_results(prepared[])
  tasks <- mirai::mirai_map(
    jobs,
    lfo_worker_fn(),
    .compute = compute
  )
  check_lfo_worker_results(tasks[])
}

lfo_worker_fn <- function() {
  fn <- function(specification) {
    context <- get("shared_context", envir = globalenv(), inherits = FALSE)
    name <- get(
      "configuration_evaluator",
      envir = globalenv(),
      inherits = FALSE
    )
    utils::getFromNamespace(name, "cgmforecast")(
      specification,
      context
    )
  }
  fn <- utils::removeSource(fn)
  environment(fn) <- baseenv()
  fn
}

check_lfo_worker_results <- function(results) {
  failed <- which(vapply(results, mirai::is_error_value, logical(1)))
  if (length(failed)) {
    stop(
      "Parallel LFO failed: ",
      as.character(results[[failed[1L]]]),
      call. = FALSE
    )
  }
  results
}

replacebg_benchmark_workers <- function() {
  workers <- suppressWarnings(as.numeric(Sys.getenv(
    "CGMFORECAST_WORKERS",
    "1"
  )))
  check_step_count(workers, "CGMFORECAST_WORKERS", 1L)
  as.integer(workers)
}
