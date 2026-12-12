map_lfo_configurations <- function(
  specifications,
  context,
  workers,
  evaluator = "evaluate_lfo_configuration",
  seed = NULL,
  memory = NULL,
  progress = FALSE
) {
  call <- rlang::caller_env()
  workers <- check_step_count(workers, "workers", 1L, call = call)
  seed <- check_seed(seed, call = call)
  jobs <- purrr::map(
    seq_len(nrow(specifications)),
    \(i) specifications[i, , drop = FALSE]
  )
  code <- environment(evaluate_lfo_configuration)
  if (workers == 1L) {
    eval_fn <- get(evaluator, envir = code, mode = "function")
    return(purrr::map(jobs, eval_fn, context = context))
  }
  if (!requireNamespace("mirai", quietly = TRUE)) {
    cli::cli_abort(
      "Parallel LFO requires {.pkg mirai}. Restore the project dependencies.",
      call = call
    )
  }

  # The installed package and targets' source-mode pipeline both use this map.
  path <- if (isNamespace(code)) getNamespaceInfo(code, "path") else getwd()
  project <- if (file.exists(file.path(path, "R", "lfo-gaussian.R"))) {
    normalizePath(path, mustWork = TRUE)
  }
  if (!is.null(project) && !requireNamespace("pkgload", quietly = TRUE)) {
    cli::cli_abort(
      "Parallel LFO from a source checkout requires {.pkg pkgload}.",
      call = call
    )
  }

  compute <- basename(tempfile("cgm-lfo-"))
  lib_paths <- .libPaths()
  with(
    mirai::daemons(
      workers,
      dispatcher = TRUE,
      seed = seed,
      memory = memory,
      .compute = compute
    ),
    {
      prepared <- mirai::everywhere(
        {
          .libPaths(lib_paths)
          Sys.setenv(
            OMP_NUM_THREADS = "1",
            OPENBLAS_NUM_THREADS = "1",
            STAN_NUM_THREADS = "1"
          )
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
      check_lfo_worker_results(prepared[], call = call)
      tasks <- mirai::mirai_map(
        jobs,
        lfo_worker_fn(),
        .compute = compute
      )
      tryCatch(
        if (isTRUE(progress)) {
          tasks[mirai::.stop, mirai::.progress]
        } else {
          tasks[mirai::.stop]
        },
        error = function(e) {
          cli::cli_abort("Parallel LFO failed.", parent = e, call = call)
        }
      )
    }
  )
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

check_lfo_worker_results <- function(results, call = rlang::caller_env()) {
  failed <- which(purrr::map_lgl(results, mirai::is_error_value))
  if (length(failed)) {
    err <- results[[failed[1L]]]
    kind <- if (mirai::is_mirai_interrupt(err)) {
      "Worker execution interrupted"
    } else if (mirai::is_mirai_error(err) && !is.null(err$message)) {
      err$message
    } else {
      as.character(err)
    }
    cli::cli_abort(
      c(
        "Parallel LFO worker initialization failed.",
        x = "{kind}"
      ),
      call = call
    )
  }
  results
}

replacebg_benchmark_workers <- function() {
  raw <- Sys.getenv("CGMFORECAST_WORKERS", "1")
  workers <- suppressWarnings(as.numeric(raw))
  check_step_count(workers, "CGMFORECAST_WORKERS", 1L)
}
