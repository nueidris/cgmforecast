.bayesian_arma_stan_cache <- new.env(parent = emptyenv())

#' Prior specification for Bayesian Gaussian and Softplus ARMA/X models
#'
#' @param intercept_var Prior variance multiplier on the intercept relative to `sigma2`.
#' @param ar_var Prior variance multiplier on each AR lag slope relative to `sigma2`.
#' @param xreg_var Prior variance multiplier on each exogenous slope relative to `sigma2`.
#' @param ma_sd Marginal prior standard deviation for each invertible MA coefficient.
#' @param a0 Inverse-gamma shape parameter for `sigma2`.
#' @param b0 Inverse-gamma rate parameter for `sigma2`.
#' @return A validated prior specification list.
#' @export
bayesian_arma_prior <- function(
  intercept_var = 100,
  ar_var = 10,
  xreg_var = 10,
  ma_sd = 1.0,
  a0 = 2,
  b0 = 25
) {
  list(
    intercept_var = check_positive_scalar(intercept_var),
    ar_var = check_positive_scalar(ar_var),
    xreg_var = check_positive_scalar(xreg_var),
    ma_sd = check_positive_scalar(ma_sd),
    a0 = check_positive_scalar(a0),
    b0 = check_positive_scalar(b0)
  )
}

ensure_rstan_toolchain <- function() {
  path_parts <- strsplit(Sys.getenv("PATH"), .Platform$path.sep, fixed = TRUE)[[
    1L
  ]]
  extra_dirs <- character()

  if (!nzchar(Sys.which("make"))) {
    make_bins <- Sys.glob("/nix/store/*gnumake-*/bin")
    make_bins <- make_bins[utils::file_test("-x", file.path(make_bins, "make"))]
    if (length(make_bins)) {
      extra_dirs <- c(extra_dirs, make_bins[[1L]])
    }
  }

  if (!nzchar(Sys.which("c++"))) {
    makeconf <- file.path(R.home("etc"), "Makeconf")
    if (file.exists(makeconf)) {
      lines <- readLines(makeconf, warn = FALSE)
      cxx_line <- grep("^CXX\\s*=", lines, value = TRUE)
      if (length(cxx_line)) {
        cxx_cmd <- sub("^CXX\\s*=\\s*", "", cxx_line[[1L]])
        cxx_bin <- strsplit(trimws(cxx_cmd), "\\s+")[[1L]][[1L]]
        if (nzchar(cxx_bin) && utils::file_test("-x", cxx_bin)) {
          extra_dirs <- c(extra_dirs, dirname(cxx_bin))
        }
      }
    }
  }

  extra_dirs <- setdiff(unique(extra_dirs), path_parts)
  if (length(extra_dirs)) {
    Sys.setenv(
      PATH = paste(c(extra_dirs, path_parts), collapse = .Platform$path.sep)
    )
  }
  invisible(TRUE)
}

resolve_bayesian_arma_stan_source <- function() {
  code <- environment(bayesian_arma_prior)
  pkg_file <- system.file("stan", "arma_gaussian.stan", package = "cgmforecast")
  if (nzchar(pkg_file) && file.exists(pkg_file)) {
    return(pkg_file)
  }
  if (isNamespace(code)) {
    pkg_path <- getNamespaceInfo(code, "path")
    src_file <- file.path(pkg_path, "inst", "stan", "arma_gaussian.stan")
    if (file.exists(src_file)) {
      return(src_file)
    }
  }
  local_file <- file.path("inst", "stan", "arma_gaussian.stan")
  if (file.exists(local_file)) {
    return(normalizePath(local_file, mustWork = TRUE))
  }
  cli::cli_abort("Could not locate {.file inst/stan/arma_gaussian.stan}.")
}

compile_bayesian_arma_stan_model <- function(
  cache_dir = file.path(tempdir(), "cgmforecast-stan")
) {
  if (!requireNamespace("rstan", quietly = TRUE)) {
    cli::cli_abort(
      "Package {.pkg rstan} is required for Bayesian ARMA/X inference."
    )
  }
  stan_file <- resolve_bayesian_arma_stan_source()
  hash <- unname(tools::md5sum(stan_file))
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  rds_path <- normalizePath(
    file.path(cache_dir, sprintf("arma_gaussian_%s.rds", hash)),
    mustWork = FALSE
  )
  if (!file.exists(rds_path)) {
    ensure_rstan_toolchain()
    mv <- tempfile("Makevars-")
    on.exit(unlink(mv), add = TRUE)
    writeLines(
      c(
        "CXX17FLAGS = -O3 -march=native -mtune=native -Wno-ignored-attributes -Wno-deprecated-declarations",
        "CXXFLAGS = -O3 -march=native -mtune=native -Wno-ignored-attributes -Wno-deprecated-declarations"
      ),
      mv
    )
    withr::local_envvar(R_MAKEVARS_USER = mv)
    model <- rstan::stan_model(file = stan_file, model_name = "arma_gaussian")
    saveRDS(model, rds_path, version = 3L, compress = FALSE)
    .bayesian_arma_stan_cache[[rds_path]] <- model
  } else if (is.null(.bayesian_arma_stan_cache[[rds_path]])) {
    .bayesian_arma_stan_cache[[rds_path]] <- readRDS(rds_path)
  }
  rds_path
}

load_bayesian_arma_stan_model <- function(model_path = NULL) {
  if (is.null(model_path)) {
    model_path <- compile_bayesian_arma_stan_model()
  }
  cached <- .bayesian_arma_stan_cache[[model_path]]
  if (!is.null(cached)) {
    return(cached)
  }
  model <- readRDS(model_path)
  .bayesian_arma_stan_cache[[model_path]] <- model
  model
}

arma_kappa_to_theta <- function(kappa) {
  q <- length(kappa)
  if (!q) {
    return(numeric())
  }
  if (q == 1L) {
    return(-kappa[1L])
  }
  if (q == 2L) {
    return(c(-kappa[1L] * (1 - kappa[2L]), -kappa[2L]))
  }
  if (q == 3L) {
    a1_2 <- kappa[1L] * (1 - kappa[2L])
    a2_2 <- kappa[2L]
    return(
      -c(
        a1_2 - kappa[3L] * a2_2,
        a2_2 - kappa[3L] * a1_2,
        kappa[3L]
      )
    )
  }
  cli::cli_abort("MA order {.arg q} must be 1, 2, or 3.")
}

arma_theta_to_kappa <- function(theta, clamp = 0.999999) {
  q <- length(theta)
  if (!q) {
    return(numeric())
  }
  a <- -as.numeric(theta)
  if (q == 1L) {
    k <- a[1L]
  } else if (q == 2L) {
    k2 <- a[2L]
    denom <- max(1 - k2, 1e-8)
    k <- c(a[1L] / denom, k2)
  } else if (q == 3L) {
    k3 <- a[3L]
    denom3 <- max(1 - k3^2, 1e-8)
    a1_2 <- (a[1L] + k3 * a[2L]) / denom3
    a2_2 <- (a[2L] + k3 * a[1L]) / denom3
    denom2 <- max(1 - a2_2, 1e-8)
    k <- c(a1_2 / denom2, a2_2, k3)
  } else {
    cli::cli_abort("MA order {.arg q} must be 1, 2, or 3.")
  }
  pmin(pmax(k, -clamp), clamp)
}

arma_polynomial_radius <- function(coef_mat, is_ma = FALSE) {
  nc <- ncol(coef_mat)
  if (!nc) {
    return(rep(0, nrow(coef_mat)))
  }
  if (nc == 1L) {
    return(abs(coef_mat[, 1L]))
  }
  sign_factor <- if (isTRUE(is_ma)) 1 else -1
  vapply(
    seq_len(nrow(coef_mat)),
    function(i) {
      coefs <- coef_mat[i, ]
      if (all(coefs == 0)) {
        return(0)
      }
      roots <- polyroot(c(1, sign_factor * coefs))
      max(1 / Mod(roots))
    },
    numeric(1L)
  )
}

build_arma_stan_data <- function(
  response,
  lags,
  segment,
  xreg = NULL,
  q,
  prior = bayesian_arma_prior(),
  tolerance = 1e-10,
  call = rlang::caller_env()
) {
  inputs <- arma_inputs(response, lags, segment, xreg)
  p <- inputs$p
  k <- inputs$k
  n <- length(response)
  design <- inputs$design
  width <- ncol(design)
  qr_d <- qr(design, tol = tolerance)
  if (qr_d$rank < width || n <= width + q + 1L) {
    cli::cli_abort(
      "Design matrix must have full column rank and enough observations.",
      call = call
    )
  }

  sc <- sqrt(n - 1)
  q_ast <- qr.Q(qr_d) * sc
  r_ast <- qr.R(qr_d) / sc
  r_ast_inv <- backsolve(r_ast, diag(width))
  c0_diag <- c(
    prior$intercept_var,
    if (p) rep(prior$ar_var, p),
    if (k) rep(prior$xreg_var, k)
  )
  seg_start <- vapply(inputs$runs, function(idx) idx[1L], integer(1L))
  seg_len <- lengths(inputs$runs)

  list(
    stan_data = list(
      N = as.integer(n),
      M = as.integer(width),
      Q = as.integer(q),
      S = as.integer(length(seg_start)),
      seg_start = array(as.integer(seg_start), dim = length(seg_start)),
      seg_len = array(as.integer(seg_len), dim = length(seg_len)),
      z = as.numeric(response),
      Q_ast = q_ast,
      R_ast_inv = r_ast_inv,
      m0 = array(rep(0, width), dim = width),
      c0_diag = array(c0_diag, dim = width),
      s0_theta = as.numeric(prior$ma_sd),
      a0 = as.numeric(prior$a0),
      b0 = as.numeric(prior$b0)
    ),
    qr_d = qr_d,
    r_ast = r_ast,
    design = design,
    p = p,
    k = k,
    q = as.integer(q),
    width = width,
    n = n
  )
}

arma_stan_initial_values <- function(
  response,
  lags,
  segment,
  xreg,
  q,
  built,
  chains,
  seed
) {
  mle <- tryCatch(
    fit_gaussian_arma(
      response = response,
      lags = lags,
      segment = segment,
      xreg = xreg,
      q = q
    ),
    error = function(e) NULL
  )
  use_mle <- !is.null(mle) &&
    isTRUE(mle$eligible) &&
    isTRUE(mle$invertible) &&
    all(is.finite(mle$coef)) &&
    is.finite(mle$sigma2) &&
    mle$sigma2 > 0

  p <- built$p
  k <- built$k
  m <- built$width
  if (use_mle) {
    alpha_init <- c(
      mle$coef[1L],
      if (p) mle$coef[1L + seq_len(p)],
      if (k) mle$coef[1L + p + q + seq_len(k)]
    )
    ma_init <- mle$coef[1L + p + seq_len(q)]
    kappa_init <- arma_theta_to_kappa(ma_init, clamp = 0.92)
    s2_init <- max(mle$sigma2, 1e-4)
  } else {
    alpha_init <- base::qr.coef(built$qr_d, response)
    kappa_init <- rep(0, q)
    resid <- as.numeric(response - built$design %*% alpha_init)
    s2_init <- max(mean(resid^2), 1e-4)
  }
  gamma_init <- as.numeric(built$r_ast %*% alpha_init)

  inits <- with_local_rng(seed, {
    purrr::map(seq_len(chains), function(chain_idx) {
      list(
        gamma = array(
          gamma_init + stats::rnorm(m, mean = 0, sd = 0.005),
          dim = m
        ),
        kappa = array(
          pmin(
            pmax(kappa_init + stats::rnorm(q, mean = 0, sd = 0.01), -0.95),
            0.95
          ),
          dim = q
        ),
        sigma2 = s2_init * exp(stats::rnorm(1L, mean = 0, sd = 0.01))
      )
    })
  })
  list(inits = inits, mle_init_used = use_mle)
}

#' Fit a structural Bayesian Gaussian ARMA/X model via Stan HMC
#'
#' @param response Finite numeric responses in chronological order within each segment.
#' @param lags Matrix of observed lags (0 to 12 columns).
#' @param segment Segment identifier per row; gaps start a new zero-initialized run.
#' @param xreg Optional exogenous predictor matrix aligned to `response`.
#' @param q Moving-average order (1, 2, or 3).
#' @param prior Prior list created by [bayesian_arma_prior()].
#' @param stan_model_path Optional precompiled `.rds` Stan model path.
#' @param chains Number of Markov chains.
#' @param warmup Warmup iterations per chain.
#' @param iter Total iterations per chain (including warmup).
#' @param adapt_delta Target NUTS acceptance statistic in `(0, 1)`.
#' @param max_treedepth Maximum NUTS tree depth.
#' @param metric Stan HMC mass matrix metric (`"dense_e"` or `"diag_e"`).
#' @param seed Deterministic RNG seed for initialization and sampling.
#' @param cores Stan intra-run chain parallelism (keep `1L` inside `mirai` workers).
#' @param tolerance Numerical tolerance for QR rank and root checks.
#' @return A `bayesian_arma_stan_fit` object with posterior draws, chain IDs,
#'   and HMC convergence/stability diagnostics.
#' @export
fit_bayesian_arma_stan <- function(
  response,
  lags,
  segment,
  xreg = NULL,
  q,
  prior = bayesian_arma_prior(),
  stan_model_path = NULL,
  chains = 4L,
  warmup = 250L,
  iter = 762L,
  adapt_delta = 0.8,
  max_treedepth = 10L,
  metric = c("dense_e", "diag_e"),
  seed = 1L,
  cores = 1L,
  tolerance = 1e-10
) {
  call <- rlang::caller_env()
  if (!requireNamespace("rstan", quietly = TRUE)) {
    cli::cli_abort(
      "Package {.pkg rstan} is required for {.fn fit_bayesian_arma_stan}.",
      call = call
    )
  }
  q <- check_scalar_int(q, min = 1L, max = 3L, call = call)
  chains <- check_scalar_int(chains, min = 1L, call = call)
  warmup <- check_scalar_int(warmup, min = 1L, call = call)
  iter <- check_scalar_int(iter, min = warmup + 1L, call = call)
  adapt_delta <- check_probability_scalar(
    adapt_delta,
    closed_right = FALSE,
    call = call
  )
  max_treedepth <- check_scalar_int(max_treedepth, min = 1L, call = call)
  metric <- rlang::arg_match(metric, error_call = call)
  seed <- check_seed(seed, call = call) %||% 1L
  cores <- check_scalar_int(cores, min = 1L, call = call)

  built <- build_arma_stan_data(
    response = response,
    lags = lags,
    segment = segment,
    xreg = xreg,
    q = q,
    prior = prior,
    tolerance = tolerance,
    call = call
  )
  init_info <- arma_stan_initial_values(
    response = response,
    lags = lags,
    segment = segment,
    xreg = xreg,
    q = q,
    built = built,
    chains = chains,
    seed = seed
  )
  stan_model <- load_bayesian_arma_stan_model(stan_model_path)

  elapsed <- unname(system.time({
    fit <- rstan::sampling(
      object = stan_model,
      data = built$stan_data,
      chains = chains,
      cores = cores,
      iter = iter,
      warmup = warmup,
      init = init_info$inits,
      seed = seed,
      refresh = 0L,
      show_messages = FALSE,
      control = list(
        metric = metric,
        adapt_delta = adapt_delta,
        max_treedepth = max_treedepth
      ),
      pars = c("alpha", "theta", "sigma2")
    )
  })[["elapsed"]])

  arr <- rstan::extract(
    fit,
    pars = c("alpha", "theta", "sigma2"),
    permuted = FALSE,
    inc_warmup = FALSE
  )
  n_keep <- dim(arr)[1L]
  n_chains <- dim(arr)[2L]
  nsim <- n_keep * n_chains
  chain_id <- rep(seq_len(n_chains), each = n_keep)

  # Reshape chain-contiguous without transposing parameter columns across draws.
  mat <- matrix(NA_real_, nrow = nsim, ncol = dim(arr)[3L])
  colnames(mat) <- dimnames(arr)$parameters
  for (c_idx in seq_len(n_chains)) {
    rows_c <- ((c_idx - 1L) * n_keep + 1L):(c_idx * n_keep)
    mat[rows_c, ] <- matrix(
      arr[, c_idx, , drop = FALSE],
      nrow = n_keep,
      ncol = dim(arr)[3L]
    )
  }

  m <- built$width
  alpha <- mat[, seq_len(m), drop = FALSE]
  colnames(alpha) <- colnames(built$design)
  theta <- mat[, m + seq_len(q), drop = FALSE]
  colnames(theta) <- paste0("ma", seq_len(q))
  sigma2 <- as.numeric(mat[, m + q + 1L])
  sigma <- sqrt(sigma2)

  if (requireNamespace("posterior", quietly = TRUE)) {
    diag_tbl <- posterior::summarise_draws(
      posterior::as_draws_array(arr),
      "rhat",
      "ess_bulk",
      "ess_tail"
    )
    max_rhat <- max(diag_tbl$rhat, na.rm = TRUE)
    min_bulk_ess <- min(diag_tbl$ess_bulk, na.rm = TRUE)
    min_tail_ess <- min(diag_tbl$ess_tail, na.rm = TRUE)
  } else {
    s <- rstan::summary(fit)$summary
    max_rhat <- max(s[, "Rhat"], na.rm = TRUE)
    min_bulk_ess <- min(s[, "n_eff"], na.rm = TRUE)
    min_tail_ess <- min_bulk_ess
  }

  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  n_divergent <- sum(purrr::map_dbl(sp, \(x) sum(x[, "divergent__"])))
  max_td_obs <- max(purrr::map_dbl(sp, \(x) max(x[, "treedepth__"])))
  max_td_hit <- sum(purrr::map_dbl(sp, \(x) {
    sum(x[, "treedepth__"] >= max_treedepth)
  }))

  ar_cols <- if (built$p > 0L) {
    alpha[, 1L + seq_len(built$p), drop = FALSE]
  } else {
    matrix(numeric(), nsim, 0L)
  }
  ar_radius <- arma_polynomial_radius(ar_cols, is_ma = FALSE)
  ma_radius <- arma_polynomial_radius(theta, is_ma = TRUE)
  frac_stationary <- mean(is.finite(ar_radius) & ar_radius < 1 - tolerance)
  frac_invertible <- mean(is.finite(ma_radius) & ma_radius < 1 - tolerance)

  structure(
    list(
      draws = list(
        alpha = alpha,
        theta = theta,
        sigma2 = sigma2,
        sigma = sigma,
        p = built$p,
        q = q,
        k = built$k,
        seed = seed
      ),
      chain_id = chain_id,
      order = built$p,
      ma_order = q,
      n_xreg = built$k,
      n = built$n,
      nsim = nsim,
      prior = prior,
      diagnostics = list(
        max_rhat = max_rhat,
        min_bulk_ess = min_bulk_ess,
        min_tail_ess = min_tail_ess,
        n_divergent = as.integer(n_divergent),
        max_treedepth_observed = as.integer(max_td_obs),
        max_treedepth_hit = as.integer(max_td_hit),
        frac_stationary = frac_stationary,
        frac_invertible = frac_invertible,
        stan_seconds = elapsed,
        mle_init_used = init_info$mle_init_used
      )
    ),
    class = "bayesian_arma_stan_fit"
  )
}
