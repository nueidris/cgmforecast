.arhmm_py_env <- new.env(parent = emptyenv())

load_arhmm_python_module <- function(
  memory_limit_mib = 1350L,
  call = rlang::caller_env()
) {
  for (pkg in c("reticulate", "tensorflow", "greta", "posterior", "loo")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      cli::cli_abort(
        "Package {.pkg {pkg}} is required for Bayesian AR-HMM inference.",
        call = call
      )
    }
  }
  options(greta_tf_float = "float32")
  if (is.null(.arhmm_py_env$mod)) {
    py_file <- system.file("python", "ar_hmm_greta.py", package = "cgmforecast")
    if (!nzchar(py_file) || !file.exists(py_file)) {
      py_file <- file.path("inst", "python", "ar_hmm_greta.py")
    }
    if (!file.exists(py_file)) {
      cli::cli_abort(
        "Could not locate {.file inst/python/ar_hmm_greta.py}.",
        call = call
      )
    }
    mod <- reticulate::import_from_path(
      "ar_hmm_greta",
      path = dirname(normalizePath(py_file, mustWork = TRUE)),
      delay_load = FALSE
    )
    gpu_info <- mod$configure_gpu(as.integer(memory_limit_mib))
    .arhmm_py_env$mod <- mod
    .arhmm_py_env$gpu_info <- gpu_info
  }
  .arhmm_py_env$mod
}

arhmm_segment_runs_zero <- function(segment) {
  n <- length(segment)
  if (!n) {
    return(list(seg_starts = integer(), seg_ends = integer()))
  }
  breaks <- which(diff(as.integer(segment)) != 0L)
  list(
    seg_starts = as.integer(c(0L, breaks)),
    seg_ends = as.integer(c(breaks - 1L, n - 1L))
  )
}

arhmm_transition_mask <- function(regimes) {
  k <- as.integer(regimes)
  e_off <- matrix(0, nrow = k * k, ncol = k * (k - 1L))
  idx <- 1L
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      if (i != j) {
        # Column-major [K, K] linear offset for (row = i, col = j)
        e_off[(j - 1L) * k + i, idx] <- 1
        idx <- idx + 1L
      }
    }
  }
  e_off
}

arhmm_greta_distrib_class <- function() {
  if (is.null(.arhmm_py_env$dist_cls)) {
    dist_cls <- greta::.internals$nodes$node_classes$distribution_node
    .arhmm_py_env$dist_cls <- R6::R6Class(
      "ar_hmm_distribution",
      inherit = dist_cls,
      public = list(
        constants = NULL,
        py_mod = NULL,
        initialize = function(beta_q, sigma, p_mat, pi0, constants, py_mod) {
          super$initialize(
            "ar_hmm",
            dim = c(1L, 1L),
            discrete = FALSE,
            multivariate = FALSE
          )
          self$constants <- constants
          self$py_mod <- py_mod
          self$add_parameter(beta_q, "beta_q", shape_matches_output = FALSE)
          self$add_parameter(sigma, "sigma", shape_matches_output = FALSE)
          self$add_parameter(p_mat, "P", shape_matches_output = FALSE)
          self$add_parameter(pi0, "pi0", shape_matches_output = FALSE)
        },
        tf_distrib = function(parameters, dag) {
          consts <- self$constants
          py_mod <- self$py_mod
          list(
            log_prob = function(x) {
              py_mod$ar_hmm_loglik_tf(
                parameters$beta_q,
                parameters$sigma,
                parameters$P,
                parameters$pi0,
                consts
              )
            }
          )
        }
      )
    )
  }
  .arhmm_py_env$dist_cls
}

arhmm_qr_basis <- function(lags, call = rlang::caller_env()) {
  x_raw <- cbind(1, lags)
  n <- nrow(x_raw)
  d <- ncol(x_raw)
  qr_x <- qr(x_raw)
  if (qr_x$rank < d) {
    cli::cli_abort(
      "AR-HMM design matrix is rank deficient ({qr_x$rank} < {d}).",
      call = call
    )
  }
  scale_qr <- sqrt(max(1L, n - 1L))
  q_star <- qr.Q(qr_x) * scale_qr
  r_star <- qr.R(qr_x) / scale_qr
  list(x_raw = x_raw, q_star = q_star, r_star = r_star, qr_x = qr_x)
}

arhmm_build_map_inits <- function(
  dag,
  beta_q,
  sigma_inc,
  P_off,
  pi0_raw,
  basis,
  response,
  regimes,
  n_restarts,
  init_free,
  seed
) {
  d <- ncol(basis$q_star)
  k <- as.integer(regimes)
  fit_ols <- stats::lm.fit(basis$x_raw, response)
  coef_ols <- ifelse(is.finite(fit_ols$coefficients), fit_ols$coefficients, 0)
  beta_q_ols <- as.numeric(basis$r_star %*% coef_ols)
  s_res <- max(stats::sd(fit_ols$residuals), 0.1)

  q_probs <- seq(0.25, 0.88, length.out = k)
  sig_base <- sort(pmax(
    0.2 * s_res,
    as.numeric(stats::quantile(abs(fit_ols$residuals), probs = q_probs))
  )) + seq(0, by = 0.25 * s_res, length.out = k)
  inc_base <- c(sig_base[1L], pmax(diff(sig_base), 0.15 * s_res))

  init_objs <- vector("list", n_restarts)
  if (is.null(init_free)) {
    init_objs[[1L]] <- greta::initials(
      beta_q = matrix(beta_q_ols, nrow = d, ncol = k),
      sigma_inc = matrix(inc_base, nrow = k, ncol = 1L),
      P_off = matrix(rep(-2.2, k * (k - 1L)), nrow = k * (k - 1L), ncol = 1L),
      pi0_raw = matrix(rep(0, k - 1L), nrow = 1L, ncol = k - 1L)
    )
  }

  inits <- vector("list", n_restarts)
  if (!is.null(init_free)) {
    base_free <- as.numeric(init_free)
    inits[[1L]] <- base_free
    if (n_restarts > 1L) {
      with_local_rng(seed, {
        for (r in 2L:n_restarts) {
          inits[[r]] <- base_free + stats::rnorm(length(base_free), 0, 0.15)
        }
      })
    }
    return(do.call(rbind, inits))
  }

  if (n_restarts > 1L) {
    with_local_rng(seed, {
      for (r in 2L:n_restarts) {
        init_objs[[r]] <- greta::initials(
          beta_q = matrix(beta_q_ols, nrow = d, ncol = k) +
            stats::rnorm(d * k, mean = 0, sd = 0.15 * s_res),
          sigma_inc = matrix(
            pmax(inc_base * exp(stats::rnorm(k, 0, 0.25)), 0.05),
            nrow = k,
            ncol = 1L
          ),
          P_off = matrix(
            stats::rnorm(k * (k - 1L), mean = -2.0, sd = 0.6),
            nrow = k * (k - 1L),
            ncol = 1L
          ),
          pi0_raw = matrix(
            stats::rnorm(k - 1L, mean = 0, sd = 0.5),
            nrow = 1L,
            ncol = k - 1L
          )
        )
      }
    })
  }

  free_list <- greta:::prep_initials(init_objs, n_restarts, dag)
  do.call(rbind, lapply(free_list, as.numeric))
}

#' Fit a Bayesian AR-HMM on GPU with greta and XLA Hessian-preconditioned HMC
#'
#' @param response Numeric vector of working-scale training glucose observations.
#' @param lags Numeric matrix (`n x p`) of lagged working-scale glucose predictors.
#' @param segment Integer vector of segment identifiers aligned with `response`.
#' @param regimes Positive integer number of latent regimes (`>= 2`).
#' @param log_jacobian Optional scalar total log-Jacobian on the training scale.
#' @param settings Optional list overriding HMC, MAP, and GPU settings.
#' @param init_free Optional numeric vector warm-starting MAP optimization.
#' @param seed Integer RNG seed for MAP restarts and HMC sampling.
#' @return A list with `draws`, `chain_id`, `x_map`, `basis`, and `diagnostics`.
#' @export
fit_bayesian_arhmm_greta <- function(
  response,
  lags,
  segment,
  regimes,
  log_jacobian = 0,
  settings = list(),
  init_free = NULL,
  seed = 42L
) {
  call <- rlang::caller_env()
  seed <- check_seed(seed, call = call)
  if (!is.numeric(response) || !length(response) || any(!is.finite(response))) {
    cli::cli_abort("{.arg response} must be a non-empty finite numeric vector.", call = call)
  }
  if (!is.matrix(lags) || !is.numeric(lags) || nrow(lags) != length(response) || ncol(lags) < 1L) {
    cli::cli_abort("{.arg lags} must be a numeric matrix aligned with {.arg response}.", call = call)
  }
  if (length(segment) != length(response)) {
    cli::cli_abort("{.arg segment} length must match {.arg response}.", call = call)
  }
  k <- check_step_count(regimes, "regimes", 2L, call = call)
  p <- ncol(lags)
  d <- p + 1L

  mem_mib <- if (!is.null(settings$gpu_memory_limit_mib)) {
    as.integer(settings$gpu_memory_limit_mib)
  } else {
    1350L
  }
  n_chains <- if (!is.null(settings$chains)) as.integer(settings$chains) else 4L
  n_burn <- if (!is.null(settings$num_burnin)) as.integer(settings$num_burnin) else 200L
  n_res <- if (!is.null(settings$num_results)) as.integer(settings$num_results) else 250L
  n_leap <- if (!is.null(settings$num_leapfrog_steps)) as.integer(settings$num_leapfrog_steps) else 10L
  init_step <- if (!is.null(settings$init_step_size)) as.numeric(settings$init_step_size) else 0.25
  tgt_acc <- if (!is.null(settings$target_accept)) as.numeric(settings$target_accept) else 0.75
  n_restarts <- if (!is.null(settings$map_restarts)) as.integer(settings$map_restarts) else 3L
  min_eig <- if (!is.null(settings$min_hessian_eig)) as.numeric(settings$min_hessian_eig) else 1.0

  py_mod <- load_arhmm_python_module(memory_limit_mib = mem_mib, call = call)
  tf <- tensorflow::tf

  basis <- arhmm_qr_basis(lags, call = call)
  runs <- arhmm_segment_runs_zero(segment)
  consts <- py_mod$build_ar_hmm_constants(
    response,
    basis$q_star,
    runs$seg_starts,
    runs$seg_ends,
    log_jac_sum = as.numeric(log_jacobian),
    dtype = tf$float32
  )

  mu_y <- mean(response)
  sd_y <- max(stats::sd(response), 1.0)
  s_res <- max(stats::sd(qr.resid(basis$qr_x, response)), 0.1)

  prior_mean_bq <- matrix(0, nrow = d, ncol = k)
  prior_mean_bq[1L, ] <- mu_y / basis$q_star[1L, 1L]
  prior_sd_bq <- matrix(2 * sd_y, nrow = d, ncol = k)
  prior_sd_bq[1L, ] <- 3 * sd_y

  beta_q <- greta::normal(mean = prior_mean_bq, sd = prior_sd_bq, dim = c(d, k))
  sigma_inc <- greta::lognormal(
    meanlog = log(max(s_res / k, 0.05)),
    sdlog = 1.0,
    dim = c(k, 1L)
  )
  matmul_g <- getExportedValue("greta", "%*%")
  l_ones <- greta::as_data(lower.tri(matrix(1, k, k), diag = TRUE) * 1.0)
  sigma <- matmul_g(l_ones, sigma_inc)

  e_off <- arhmm_transition_mask(k)
  P_off <- greta::normal(mean = -2.0, sd = 1.5, dim = c(k * (k - 1L), 1L))
  lp_vec <- matmul_g(greta::as_data(e_off), P_off)
  dim(lp_vec) <- c(k, k)
  lp_max <- greta::apply(lp_vec, 1L, "max")
  exp_lp <- exp(greta::sweep(lp_vec, 1L, lp_max, "-"))
  p_mat <- greta::sweep(exp_lp, 1L, matmul_g(exp_lp, greta::as_data(rep(1, k))), "/")

  pi0_raw <- greta::normal(mean = 0.0, sd = 1.5, dim = c(1L, k - 1L))
  pi0 <- t(greta::imultilogit(pi0_raw))

  dist_cls <- arhmm_greta_distrib_class()
  y_dummy <- greta::as_data(0.0)
  greta::distribution(y_dummy) <- greta::.internals$greta_arrays$as.greta_array(
    dist_cls$new(beta_q, sigma, p_mat, pi0, consts, py_mod)$user_node
  )

  m <- greta::model(beta_q, sigma, p_mat, pi0)
  dag <- m$dag
  lp_raw <- dag$generate_log_prob_function("adjusted")

  x_inits <- arhmm_build_map_inits(
    dag = dag,
    beta_q = beta_q,
    sigma_inc = sigma_inc,
    P_off = P_off,
    pi0_raw = pi0_raw,
    basis = basis,
    response = response,
    regimes = k,
    n_restarts = n_restarts,
    init_free = init_free,
    seed = seed
  )
  n_free <- ncol(x_inits)
  engine <- py_mod$make_ar_hmm_engine(lp_raw, n_free)

  map_t <- system.time({
    map_res <- engine$map_free_state(x_inits)
  })[["elapsed"]]

  hess_t <- system.time({
    hess_res <- engine$compute_hessian_preconditioner(map_res$x_map, min_eig = min_eig)
  })[["elapsed"]]

  hmc_t <- system.time({
    hmc_res <- engine$run_xla_hmc_dense(
      map_res$x_map,
      hess_res$l_cov,
      n_chains = n_chains,
      num_burnin = n_burn,
      num_results = n_res,
      num_leapfrog_steps = n_leap,
      init_step_size = init_step,
      target_accept = tgt_acc,
      seed = seed
    )
  })[["elapsed"]]

  x_samples <- hmc_res$x_samples
  n_draws <- n_res * n_chains
  flat_free <- matrix(x_samples, nrow = n_draws, ncol = n_free)
  traced <- lapply(
    dag$define_trace_values_batch(tf$constant(flat_free, dtype = tf$float32)),
    function(x) x$numpy()
  )

  # Map QR regression coefficients back to original [1, y_lag_1..p] basis
  beta_q_arr <- reticulate::py_to_r(traced$beta_q)
  beta_q_mat <- matrix(aperm(beta_q_arr, c(2L, 1L, 3L)), nrow = d, ncol = n_draws * k)
  beta_orig_mat <- backsolve(basis$r_star, beta_q_mat)
  beta_arr <- aperm(
    array(beta_orig_mat, dim = c(d, n_draws, k)),
    c(2L, 1L, 3L)
  )

  sigma_mat <- matrix(as.numeric(traced$sigma), nrow = n_draws, ncol = k)
  p_arr <- array(as.numeric(traced$p_mat), dim = c(n_draws, k, k))
  pi0_mat <- matrix(as.numeric(traced$pi0), nrow = n_draws, ncol = k)

  # Enforce strict simplex normalization in float64
  p_arr <- sweep(p_arr, c(1L, 2L), apply(p_arr, c(1L, 2L), sum), "/")
  pi0_mat <- pi0_mat / rowSums(pi0_mat)

  extract_var <- function(j) {
    v <- x_samples[, , j, drop = FALSE]
    dim(v) <- c(n_res, n_chains)
    v
  }
  rhats <- vapply(
    seq_len(n_free),
    function(j) posterior::rhat(extract_var(j)),
    numeric(1L)
  )
  bulk_ess <- vapply(
    seq_len(n_free),
    function(j) posterior::ess_bulk(extract_var(j)),
    numeric(1L)
  )
  tail_ess <- vapply(
    seq_len(n_free),
    function(j) posterior::ess_tail(extract_var(j)),
    numeric(1L)
  )

  list(
    draws = list(
      beta = beta_arr,
      sigma = sigma_mat,
      P = p_arr,
      pi0 = pi0_mat,
      seed = seed
    ),
    chain_id = rep(seq_len(n_chains), each = n_res),
    x_map = as.numeric(map_res$x_map),
    diagnostics = list(
      map_converged = isTRUE(map_res$converged),
      map_iterations = as.integer(map_res$num_iterations),
      map_seconds = unname(map_t),
      hess_seconds = unname(hess_t),
      hmc_seconds = unname(hmc_t),
      fit_seconds = unname(map_t + hess_t + hmc_t),
      accept_rate = as.numeric(hmc_res$accept_rate),
      final_step_size = as.numeric(hmc_res$final_step_size),
      n_divergent = as.integer(hmc_res$n_divergent),
      median_rhat = stats::median(rhats, na.rm = TRUE),
      max_rhat = max(rhats, na.rm = TRUE),
      median_bulk_ess = stats::median(bulk_ess, na.rm = TRUE),
      min_bulk_ess = min(bulk_ess, na.rm = TRUE),
      min_tail_ess = min(tail_ess, na.rm = TRUE),
      hess_asym_rel = as.numeric(hess_res$hess_asym_rel),
      min_hess_eig = min(as.numeric(hess_res$eigvals_raw)),
      n_free = as.integer(n_free)
    )
  )
}

fit_bayesian_arhmm_isolated <- function(
  response,
  lags,
  segment,
  regimes,
  log_jacobian = 0,
  settings = list(),
  init_free = NULL,
  seed = 42L,
  call = rlang::caller_env()
) {
  script_path <- if (!is.null(settings$stage_fit_script)) {
    as.character(settings$stage_fit_script)
  } else {
    file.path("scripts", "fit-single-arhmm-stage.R")
  }
  if (!file.exists(script_path)) {
    cli::cli_abort("Could not locate isolated stage fit script {.file {script_path}}.", call = call)
  }

  in_rds <- tempfile(pattern = "arhmm_stage_in_", fileext = ".rds")
  out_rds <- tempfile(pattern = "arhmm_stage_out_", fileext = ".rds")
  on.exit(unlink(c(in_rds, out_rds)), add = TRUE)

  child_settings <- settings
  child_settings$isolate_gpu_fit <- FALSE
  saveRDS(
    list(
      response = response,
      lags = lags,
      segment = segment,
      regimes = regimes,
      log_jacobian = log_jacobian,
      settings = child_settings,
      init_free = init_free,
      seed = seed
    ),
    in_rds
  )

  rscript_bin <- file.path(R.home("bin"), "Rscript")
  run_res <- processx::run(
    command = rscript_bin,
    args = c(script_path, "--in-rds", in_rds, "--out-rds", out_rds),
    error_on_status = FALSE
  )
  if (!identical(run_res$status, 0L) || !file.exists(out_rds)) {
    cli::cli_abort(
      c(
        "Isolated GPU stage fit subprocess failed (status {run_res$status}).",
        "i" = run_res$stderr
      ),
      call = call
    )
  }
  readRDS(out_rds)
}

fit_bayesian_arhmm_dispatch <- function(
  response,
  lags,
  segment,
  regimes,
  log_jacobian = 0,
  settings = list(),
  init_free = NULL,
  seed = 42L,
  call = rlang::caller_env()
) {
  if (isTRUE(settings$isolate_gpu_fit)) {
    fit_bayesian_arhmm_isolated(
      response = response,
      lags = lags,
      segment = segment,
      regimes = regimes,
      log_jacobian = log_jacobian,
      settings = settings,
      init_free = init_free,
      seed = seed,
      call = call
    )
  } else {
    fit_bayesian_arhmm_greta(
      response = response,
      lags = lags,
      segment = segment,
      regimes = regimes,
      log_jacobian = log_jacobian,
      settings = settings,
      init_free = init_free,
      seed = seed
    )
  }
}
