# Exact M-step-ahead (M-SAP, Bürkner et al. 2020) LFO-CV model evaluation and selection

#' Closed-form Multivariate Student-t log predictive density for a conjugate NIG block
#'
#' Computes `log p(y_{block} | post)` analytically in closed form for `m >= 0`
#' observations sharing a single Normal-Inverse-Gamma posterior `(m, R, a, b)`.
#'
#' @param r_vec Numeric residual vector `z - X %*% m` of length `m`.
#' @param W_mat Numeric matrix `R^{-T} X^T` of dimension `d x m`.
#' @param a,b Positive Inverse-Gamma posterior shape and rate hyperparameters.
#' @return Scalar latent log predictive density (excluding observation Jacobian).
#' @export
nig_msap_block_lpd <- function(r_vec, W_mat, a, b) {
  m <- length(r_vec)
  if (m == 0L) {
    return(0)
  }
  if (m == 1L) {
    v <- 1 + sum(W_mat * W_mat)
    return(
      lgamma(a + 0.5) -
        lgamma(a) -
        0.5 * log(2 * pi * b) -
        0.5 * log(v) -
        (a + 0.5) * log1p((r_vec * r_vec / v) / (2 * b))
    )
  }
  v_mat <- diag(m) + crossprod(W_mat)
  chol_v <- chol(v_mat)
  logdet_v <- 2 * sum(log(diag(chol_v)))
  quad <- sum(backsolve(chol_v, r_vec, transpose = TRUE)^2)
  lgamma(a + 0.5 * m) -
    lgamma(a) -
    0.5 * m * log(2 * pi * b) -
    0.5 * logdet_v -
    (a + 0.5 * m) * log1p(quad / (2 * b))
}

#' Build lightweight stage context for M = 12-step-ahead (1-hour) LFO selection
#'
#' @param frozen_data Canonical frozen ReplaceBG training data frame.
#' @param repl_cfg Replication config list (`orders`, `insulin_history_steps`, `stride_steps`).
#' @param ar_prior_spec Validated NIG prior settings for AR/X.
#' @param setar_prior_spec Validated NIG prior settings for Velocity-SETAR/X.
#' @param block_steps Expanding-prefix validation block size (default `72L`).
#' @param M Positive integer horizon block length (`12L` = 1 hour at 5-min cadence).
#' @param setar_thresholds Length-two increasing velocity cutoffs (default `c(-2, 2)`).
#' @return A list with slim training design, segment labels, precomputed stage OOS
#'   blocks, and validated prior specs ready for parallel dispatch.
#' @export
prepare_msap_context <- function(
  frozen_data,
  repl_cfg,
  ar_prior_spec = NULL,
  setar_prior_spec = NULL,
  block_steps = 72L,
  M = 12L,
  setar_thresholds = c(-2, 2)
) {
  M <- check_step_count(M, "M", 1L)
  prepared <- prepare_gaussian_lfo(
    data = frozen_data,
    max_order = max(repl_cfg$orders),
    block_steps = as.integer(block_steps),
    insulin_history_steps = repl_cfg$insulin_history_steps,
    stride_steps = repl_cfg$stride_steps,
    bolus_spline = TRUE
  )
  ctx <- prepare_lfo_innovation_context(prepared, max_ma_order = 2L)
  orig <- prepared$origins
  n_orig <- nrow(orig)

  dt <- data.table::as.data.table(frozen_data)
  data.table::setkey(dt, participant_id, timestamp)
  fut_mat <- matrix(NA_real_, nrow = n_orig, ncol = M)
  for (h in seq_len(M)) {
    fut_mat[, h] <- dt[
      .(orig$participant_id, orig$timestamp + h * 300),
      glucose_mg_dl
    ]
  }
  if (any(!is.finite(fut_mat))) {
    stop("Missing future glucose values within M-step-ahead windows.", call. = FALSE)
  }

  design <- ctx$design
  design_regime <- velocity_regime(
    (design$lags[, 1L] - design$lags[, 4L]) / 15,
    thresholds = setar_thresholds
  )
  k_x <- ncol(design$xreg)

  stages <- lapply(ctx$stages, function(st) {
    rows <- st$rows
    n_s <- length(rows)
    # Build chronological [t0-11 .. t0, t0+1 .. t0+M] per origin to extract newest-first lags at h = 1..M.
    seq_mat <- cbind(
      ctx$history[rows, 12:1, drop = FALSE],
      fut_mat[rows, , drop = FALSE]
    )
    lags_3d <- array(NA_real_, dim = c(n_s, M, 12L))
    lag_offsets <- seq_len(12L)
    for (h in seq_len(M)) {
      lags_3d[, h, ] <- seq_mat[, 12L + h - lag_offsets, drop = FALSE]
    }
    lags_perm <- aperm(lags_3d, c(2L, 1L, 3L))
    dim(lags_perm) <- c(n_s * M, 12L)

    scen_perm <- aperm(st$scenario[, seq_len(M), , drop = FALSE], c(2L, 1L, 3L))
    dim(scen_perm) <- c(n_s * M, k_x)

    list(
      number = st$number,
      train = st$train,
      rows = rows,
      n_origins = n_s,
      patient_id = orig$participant_id[rows],
      innov_rows_q1 = ctx$innovation_rows[rows, 1L, drop = FALSE],
      innov_rows_q2 = ctx$innovation_rows[rows, 1:2, drop = FALSE],
      oos_y = as.vector(t(fut_mat[rows, , drop = FALSE])),
      oos_lags = lags_perm,
      oos_regime = velocity_regime(
        (lags_perm[, 1L] - lags_perm[, 4L]) / 15,
        thresholds = setar_thresholds
      ),
      oos_xreg = scen_perm
    )
  })

  list(
    M = as.integer(M),
    design = design,
    design_regime = design_regime,
    setar_thresholds = as.numeric(setar_thresholds),
    segment = ctx$segment,
    stages = stages,
    ar_prior_spec = ar_prior_spec,
    setar_prior_spec = setar_prior_spec
  )
}

#' Build the candidate specification table across cheap model families
#'
#' @param profile_dir Directory containing benchmark subfolders with frozen `profiles.csv`.
#' @param include_bayesian Logical; whether to include Bayesian NIG AR/X and SETAR/X.
#' @param profile_files Optional named list (`ar`, `arma`, `csetar`, `bsetar`) overriding
#'   default `profiles.csv` paths under `profile_dir`.
#' @param setar_shared_tail_order Logical; if `TRUE`, tie `p3 = p2` across
#'   declining and rising velocity regimes (`SETAR(p1,p2)` / `SETARX(p1,p2)`).
#' @param setar_r1_orders,setar_r2_orders,setar_r3_orders Integer order grids for
#'   SETAR/X regimes (`setar_r3_orders` is ignored when `setar_shared_tail_order = TRUE`).
#' @return Data frame of candidate specifications with frozen softplus scales.
#' @export
build_msap_specifications <- function(
  profile_dir = "outputs",
  include_bayesian = TRUE,
  profile_files = NULL,
  setar_shared_tail_order = FALSE,
  setar_r1_orders = 1:12,
  setar_r2_orders = 1:4,
  setar_r3_orders = 1:4
) {
  ar_path <- profile_files$ar %||% file.path(profile_dir, "replacebg-bayesian-ar/profiles.csv")
  arma_path <- profile_files$arma %||% file.path(profile_dir, "replacebg-arma/profiles.csv")
  cset_path <- profile_files$csetar %||% file.path(profile_dir, "replacebg-setar/profiles.csv")
  bset_path <- profile_files$bsetar %||% file.path(profile_dir, "replacebg-bayesian-setar/profiles.csv")

  p_ar <- as.data.frame(data.table::fread(ar_path))
  p_arma <- as.data.frame(data.table::fread(arma_path))
  p_cset <- as.data.frame(data.table::fread(cset_path))
  p_bset <- if (isTRUE(include_bayesian)) as.data.frame(data.table::fread(bset_path)) else NULL

  prefix_c <- c(identity = "", log = "Log-", softplus = "Softplus-")
  prefix_b <- c(identity = "Bayes-", softplus = "Bayes-Softplus-")

  # 1) Classical AR / ARX (72)
  c_ar <- expand.grid(
    p = 1:12,
    transformation = c("identity", "log", "softplus"),
    bolus_spline = c(FALSE, TRUE),
    stringsAsFactors = FALSE
  )
  c_ar$paradigm <- "Classical"
  c_ar$family <- ifelse(c_ar$bolus_spline, "ARX", "AR")
  c_ar$q <- NA_integer_
  c_ar$p1 <- NA_integer_
  c_ar$p2 <- NA_integer_
  c_ar$p3 <- NA_integer_
  c_ar$model <- paste0(prefix_c[c_ar$transformation], c_ar$family, "(", c_ar$p, ")")
  key_ar <- paste(p_ar$order, p_ar$bolus_spline, sep = "|")
  c_ar$scale <- ifelse(
    c_ar$transformation == "softplus",
    p_ar$scale[match(paste(c_ar$p, c_ar$bolus_spline, sep = "|"), key_ar)],
    NA_real_
  )

  # 2) Classical ARMA / ARMAX (156)
  c_arma <- expand.grid(
    p = 0:12,
    q = 1:2,
    transformation = c("identity", "log", "softplus"),
    bolus_spline = c(FALSE, TRUE),
    stringsAsFactors = FALSE
  )
  c_arma$paradigm <- "Classical"
  c_arma$family <- ifelse(c_arma$bolus_spline, "ARMAX", "ARMA")
  c_arma$p1 <- NA_integer_
  c_arma$p2 <- NA_integer_
  c_arma$p3 <- NA_integer_
  c_arma$model <- paste0(
    prefix_c[c_arma$transformation],
    c_arma$family,
    "(",
    c_arma$p,
    ",",
    c_arma$q,
    ")"
  )
  key_arma <- paste(p_arma$order, p_arma$ma_order, p_arma$bolus_spline, sep = "|")
  c_arma$scale <- ifelse(
    c_arma$transformation == "softplus",
    p_arma$scale[match(paste(c_arma$p, c_arma$q, c_arma$bolus_spline, sep = "|"), key_arma)],
    NA_real_
  )

  # 3) Classical Velocity-SETAR / SETARX
  if (isTRUE(setar_shared_tail_order)) {
    c_set <- expand.grid(
      p1 = setar_r1_orders,
      p2 = setar_r2_orders,
      transformation = c("identity", "log", "softplus"),
      bolus_spline = c(FALSE, TRUE),
      stringsAsFactors = FALSE
    )
    c_set$p3 <- c_set$p2
  } else {
    c_set <- expand.grid(
      p1 = setar_r1_orders,
      p2 = setar_r2_orders,
      p3 = setar_r3_orders,
      transformation = c("identity", "log", "softplus"),
      bolus_spline = c(FALSE, TRUE),
      stringsAsFactors = FALSE
    )
  }
  c_set$paradigm <- "Classical"
  c_set$family <- ifelse(c_set$bolus_spline, "SETARX", "SETAR")
  c_set$p <- NA_integer_
  c_set$q <- NA_integer_
  c_set$model <- if (isTRUE(setar_shared_tail_order)) {
    paste0(
      prefix_c[c_set$transformation],
      c_set$family,
      "(",
      c_set$p1,
      ",",
      c_set$p2,
      ")"
    )
  } else {
    paste0(
      prefix_c[c_set$transformation],
      c_set$family,
      "(",
      c_set$p1,
      ",",
      c_set$p2,
      ",",
      c_set$p3,
      ")"
    )
  }
  key_cset <- paste(p_cset$p1, p_cset$p2, p_cset$p3, p_cset$bolus_spline, sep = "|")
  c_set$scale <- ifelse(
    c_set$transformation == "softplus",
    p_cset$scale[match(paste(c_set$p1, c_set$p2, c_set$p3, c_set$bolus_spline, sep = "|"), key_cset)],
    NA_real_
  )

  # 4) Bayesian Conjugate NIG AR / ARX (48) & 5) Bayesian SETAR / SETARX
  cols <- c(
    "paradigm",
    "family",
    "model",
    "transformation",
    "bolus_spline",
    "p",
    "q",
    "p1",
    "p2",
    "p3",
    "scale"
  )
  spec_parts <- list(c_ar[, cols], c_arma[, cols], c_set[, cols])
  if (isTRUE(include_bayesian)) {
    b_ar <- expand.grid(
      p = 1:12,
      transformation = c("identity", "softplus"),
      bolus_spline = c(FALSE, TRUE),
      stringsAsFactors = FALSE
    )
    b_ar$paradigm <- "Bayesian"
    b_ar$family <- ifelse(b_ar$bolus_spline, "ARX", "AR")
    b_ar$q <- NA_integer_
    b_ar$p1 <- NA_integer_
    b_ar$p2 <- NA_integer_
    b_ar$p3 <- NA_integer_
    b_ar$model <- paste0(prefix_b[b_ar$transformation], b_ar$family, "(", b_ar$p, ")")
    b_ar$scale <- ifelse(
      b_ar$transformation == "softplus",
      p_ar$scale[match(paste(b_ar$p, b_ar$bolus_spline, sep = "|"), key_ar)],
      NA_real_
    )

    if (isTRUE(setar_shared_tail_order)) {
      b_set <- expand.grid(
        p1 = setar_r1_orders,
        p2 = setar_r2_orders,
        transformation = c("identity", "softplus"),
        bolus_spline = c(FALSE, TRUE),
        stringsAsFactors = FALSE
      )
      b_set$p3 <- b_set$p2
    } else {
      b_set <- expand.grid(
        p1 = setar_r1_orders,
        p2 = setar_r2_orders,
        p3 = setar_r3_orders,
        transformation = c("identity", "softplus"),
        bolus_spline = c(FALSE, TRUE),
        stringsAsFactors = FALSE
      )
    }
    b_set$paradigm <- "Bayesian"
    b_set$family <- ifelse(b_set$bolus_spline, "SETARX", "SETAR")
    b_set$p <- NA_integer_
    b_set$q <- NA_integer_
    b_set$model <- if (isTRUE(setar_shared_tail_order)) {
      paste0(
        prefix_b[b_set$transformation],
        b_set$family,
        "(",
        b_set$p1,
        ",",
        b_set$p2,
        ")"
      )
    } else {
      paste0(
        prefix_b[b_set$transformation],
        b_set$family,
        "(",
        b_set$p1,
        ",",
        b_set$p2,
        ",",
        b_set$p3,
        ")"
      )
    }
    key_bset <- paste(p_bset$p1, p_bset$p2, p_bset$p3, p_bset$bolus_spline, sep = "|")
    b_set$scale <- ifelse(
      b_set$transformation == "softplus",
      p_bset$scale[match(paste(b_set$p1, b_set$p2, b_set$p3, b_set$bolus_spline, sep = "|"), key_bset)],
      NA_real_
    )
    spec_parts <- c(spec_parts, list(b_ar[, cols], b_set[, cols]))
  }

  specs <- as.data.frame(data.table::rbindlist(spec_parts))
  sp_rows <- specs$transformation == "softplus"
  if (any(!is.finite(specs$scale[sp_rows]))) {
    bad <- specs$model[sp_rows & !is.finite(specs$scale)]
    stop("Missing frozen softplus scale for: ", paste(head(bad, 5L), collapse = ", "), call. = FALSE)
  }
  specs
}

merge_ar_stats <- function(acc, delta) {
  if (is.null(acc)) {
    delta
  } else if (is.null(delta)) {
    acc
  } else {
    add_gaussian_ar_stats(acc, delta)
  }
}

score_msap_classical_ar <- function(spec, ctx) {
  design <- ctx$design
  M <- ctx$M
  p <- as.integer(spec$p)
  trans <- spec$transformation
  sc <- lfo_scale(trans, spec$scale)
  bolus <- isTRUE(spec$bolus_spline)
  n_xreg <- if (bolus) ncol(design$xreg) else 0L

  resp_z <- transform_glucose(design$response, trans, sc)
  lags_z <- transform_glucose(design$lags[, seq_len(p), drop = FALSE], trans, sc)

  n_stages <- length(ctx$stages)
  lpd_list <- vector("list", n_stages)
  pid_list <- vector("list", n_stages)
  cur_stats <- NULL
  added <- logical(length(design$tranche))
  eligible <- TRUE
  reason <- ""

  for (s_idx in seq_len(n_stages)) {
    st <- ctx$stages[[s_idx]]
    new_rows <- !added & design$tranche < st$number
    idx <- which(new_rows)
    if (length(idx)) {
      delta <- gaussian_ar_stats(
        resp_z[idx],
        lags_z[idx, , drop = FALSE],
        xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
      )
      cur_stats <- merge_ar_stats(cur_stats, delta)
      added[new_rows] <- TRUE
    }
    fit <- fit_gaussian_ar_stats(cur_stats, stability_policy = "exclude")
    if (!isTRUE(fit$eligible)) {
      eligible <- FALSE
      reason <- paste0("stage", st$number, ":", fit$failure_reason)
      break
    }
    z_oos <- transform_glucose(st$oos_y, trans, sc)
    l_oos <- transform_glucose(st$oos_lags[, seq_len(p), drop = FALSE], trans, sc)
    lj_oos <- glucose_log_jacobian(st$oos_y, trans, sc)

    mu <- fit$coef[1L] + as.vector(l_oos %*% fit$coef[1L + seq_len(p)])
    if (n_xreg) {
      mu <- mu + as.vector(st$oos_xreg %*% fit$coef[1L + p + seq_len(n_xreg)])
    }
    ll_rows <- stats::dnorm(z_oos, mean = mu, sd = sqrt(fit$sigma2), log = TRUE) + lj_oos
    lpd_list[[s_idx]] <- rowSums(matrix(ll_rows, nrow = st$n_origins, ncol = M, byrow = TRUE))
    pid_list[[s_idx]] <- st$patient_id
  }

  list(eligible = eligible, reason = reason, lpd = lpd_list, pid = pid_list)
}

score_msap_classical_arma <- function(spec, ctx) {
  design <- ctx$design
  M <- ctx$M
  p <- as.integer(spec$p)
  q <- as.integer(spec$q)
  trans <- spec$transformation
  sc <- lfo_scale(trans, spec$scale)
  bolus <- isTRUE(spec$bolus_spline)
  n_xreg <- if (bolus) ncol(design$xreg) else 0L

  resp_z <- transform_glucose(design$response, trans, sc)
  lags_z <- if (p > 0L) {
    transform_glucose(design$lags[, seq_len(p), drop = FALSE], trans, sc)
  } else {
    matrix(numeric(), nrow = length(resp_z), ncol = 0L)
  }
  xr_all <- if (bolus) design$xreg else NULL

  n_stages <- length(ctx$stages)
  lpd_list <- vector("list", n_stages)
  pid_list <- vector("list", n_stages)
  eligible <- TRUE
  reason <- ""

  for (s_idx in seq_len(n_stages)) {
    st <- ctx$stages[[s_idx]]
    tr <- st$train
    fit <- fit_gaussian_arma(
      resp_z[tr],
      lags_z[tr, , drop = FALSE],
      segment = ctx$segment[tr],
      xreg = if (bolus) xr_all[tr, , drop = FALSE] else NULL,
      q = q,
      stability_policy = "exclude"
    )
    if (!isTRUE(fit$eligible)) {
      eligible <- FALSE
      reason <- paste0("stage", st$number, ":", fit$failure_reason)
      break
    }

    lookup <- if (q == 1L) st$innov_rows_q1 else st$innov_rows_q2
    last_u <- max(c(0L, lookup), na.rm = TRUE)
    usable <- seq_len(last_u)
    innovations <- if (length(usable)) {
      gaussian_arma_innovations(
        fit,
        resp_z[usable],
        lags_z[usable, , drop = FALSE],
        segment = ctx$segment[usable],
        xreg = if (bolus) xr_all[usable, , drop = FALSE] else NULL
      )
    } else {
      numeric()
    }
    state <- matrix(innovations[lookup], nrow = st$n_origins, ncol = q)
    state[is.na(lookup)] <- 0

    c0 <- fit$coef[1L]
    phi <- if (p > 0L) fit$coef[1L + seq_len(p)] else numeric()
    theta <- fit$coef[1L + p + seq_len(q)]
    beta <- if (n_xreg) fit$coef[1L + p + q + seq_len(n_xreg)] else numeric()
    sd_fit <- sqrt(fit$sigma2)

    z_oos <- transform_glucose(st$oos_y, trans, sc)
    l_oos <- if (p > 0L) {
      transform_glucose(st$oos_lags[, seq_len(p), drop = FALSE], trans, sc)
    } else {
      NULL
    }
    lj_oos <- glucose_log_jacobian(st$oos_y, trans, sc)

    lpd_stage <- numeric(st$n_origins)
    for (h in seq_len(M)) {
      step_idx <- seq.int(h, st$n_origins * M, by = M)
      mu_h <- rep(c0, st$n_origins) + as.vector(state %*% theta)
      if (p > 0L) {
        mu_h <- mu_h + as.vector(l_oos[step_idx, , drop = FALSE] %*% phi)
      }
      if (n_xreg) {
        mu_h <- mu_h + as.vector(st$oos_xreg[step_idx, , drop = FALSE] %*% beta)
      }
      e_h <- z_oos[step_idx] - mu_h
      lpd_stage <- lpd_stage +
        stats::dnorm(e_h, mean = 0, sd = sd_fit, log = TRUE) +
        lj_oos[step_idx]
      if (q == 1L) {
        state[, 1L] <- e_h
      } else {
        state <- cbind(e_h, state[, seq_len(q - 1L), drop = FALSE])
      }
    }
    lpd_list[[s_idx]] <- lpd_stage
    pid_list[[s_idx]] <- st$patient_id
  }

  list(eligible = eligible, reason = reason, lpd = lpd_list, pid = pid_list)
}

score_msap_classical_setar <- function(spec, ctx) {
  design <- ctx$design
  M <- ctx$M
  orders <- c(as.integer(spec$p1), as.integer(spec$p2), as.integer(spec$p3))
  max_p <- max(orders)
  trans <- spec$transformation
  sc <- lfo_scale(trans, spec$scale)
  bolus <- isTRUE(spec$bolus_spline)
  n_xreg <- if (bolus) ncol(design$xreg) else 0L

  resp_z <- transform_glucose(design$response, trans, sc)
  lags_z <- transform_glucose(design$lags[, seq_len(max_p), drop = FALSE], trans, sc)
  resp_jac <- glucose_log_jacobian(design$response, trans, sc)

  n_stages <- length(ctx$stages)
  lpd_list <- vector("list", n_stages)
  pid_list <- vector("list", n_stages)
  cur_stats <- vector("list", 3L)
  cum_jac <- 0
  added <- logical(length(design$tranche))
  eligible <- TRUE
  reason <- ""

  for (s_idx in seq_len(n_stages)) {
    st <- ctx$stages[[s_idx]]
    new_rows <- !added & design$tranche < st$number
    for (r in 1:3) {
      idx <- which(new_rows & ctx$design_regime == r)
      if (length(idx)) {
        delta <- gaussian_ar_stats(
          resp_z[idx],
          lags_z[idx, seq_len(orders[r]), drop = FALSE],
          xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
        )
        cur_stats[[r]] <- merge_ar_stats(cur_stats[[r]], delta)
      }
    }
    cum_jac <- cum_jac + sum(resp_jac[new_rows])
    added[new_rows] <- TRUE

    reg_fits <- lapply(1:3, function(r) {
      fit_setar_regime_stats(
        cur_stats[[r]],
        order = orders[r],
        n_xreg = n_xreg,
        stability_policy = "allow",
        tolerance = 1e-10,
        condition_limit = 1e10
      )
    })
    fit <- assemble_velocity_setar_fit(
      regime_fits = reg_fits,
      orders = orders,
      n_xreg = n_xreg,
      transformation = trans,
      scale = sc,
      log_jacobian = cum_jac,
      stability_policy = "allow",
      condition_limit = 1e10,
      thresholds = ctx$setar_thresholds %||% c(-2, 2)
    )
    if (!isTRUE(fit$eligible)) {
      eligible <- FALSE
      reason <- paste0("stage", st$number, ":", fit$failure_reason)
      break
    }

    z_oos <- transform_glucose(st$oos_y, trans, sc)
    l_oos <- transform_glucose(st$oos_lags[, seq_len(max_p), drop = FALSE], trans, sc)
    lj_oos <- glucose_log_jacobian(st$oos_y, trans, sc)

    mu <- numeric(length(z_oos))
    sd_vec <- numeric(length(z_oos))
    for (r in 1:3) {
      idx <- which(st$oos_regime == r)
      if (length(idx)) {
        rf <- fit$regimes[[r]]
        pr <- orders[r]
        cf <- rf$coef
        mu_r <- cf[1L] + as.vector(l_oos[idx, seq_len(pr), drop = FALSE] %*% cf[1L + seq_len(pr)])
        if (n_xreg) {
          mu_r <- mu_r + as.vector(st$oos_xreg[idx, , drop = FALSE] %*% cf[1L + pr + seq_len(n_xreg)])
        }
        mu[idx] <- mu_r
        sd_vec[idx] <- sqrt(rf$sigma2)
      }
    }
    ll_rows <- stats::dnorm(z_oos, mean = mu, sd = sd_vec, log = TRUE) + lj_oos
    lpd_list[[s_idx]] <- rowSums(matrix(ll_rows, nrow = st$n_origins, ncol = M, byrow = TRUE))
    pid_list[[s_idx]] <- st$patient_id
  }

  list(eligible = eligible, reason = reason, lpd = lpd_list, pid = pid_list)
}

score_msap_bayesian_ar <- function(spec, ctx) {
  design <- ctx$design
  M <- ctx$M
  p <- as.integer(spec$p)
  trans <- spec$transformation
  sc <- lfo_scale(trans, spec$scale)
  bolus <- isTRUE(spec$bolus_spline)
  n_xreg <- if (bolus) ncol(design$xreg) else 0L

  resp_z <- transform_glucose(design$response, trans, sc)
  lags_z <- transform_glucose(design$lags[, seq_len(p), drop = FALSE], trans, sc)
  resp_jac <- glucose_log_jacobian(design$response, trans, sc)

  n_stages <- length(ctx$stages)
  lpd_list <- vector("list", n_stages)
  pid_list <- vector("list", n_stages)
  cur_post <- build_bayesian_prior(p, n_xreg, ctx$ar_prior_spec)
  added <- logical(length(design$tranche))
  eligible <- TRUE
  reason <- ""

  for (s_idx in seq_len(n_stages)) {
    st <- ctx$stages[[s_idx]]
    new_rows <- !added & design$tranche < st$number
    idx <- which(new_rows)
    st_delta <- if (length(idx)) {
      gaussian_ar_stats(
        resp_z[idx],
        lags_z[idx, , drop = FALSE],
        xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
      )
    } else {
      NULL
    }
    jac_delta <- if (length(idx)) sum(resp_jac[idx]) else 0
    added[new_rows] <- TRUE
    cur_post <- nig_posterior_from_stats(
      stats = st_delta,
      prior = cur_post,
      transformation = trans,
      scale = sc,
      log_jacobian = jac_delta
    )
    if (!isTRUE(cur_post$eligible)) {
      eligible <- FALSE
      reason <- paste0("stage", st$number, ":", cur_post$failure_reason)
      break
    }

    z_oos <- transform_glucose(st$oos_y, trans, sc)
    l_oos <- transform_glucose(st$oos_lags[, seq_len(p), drop = FALSE], trans, sc)
    lj_oos <- glucose_log_jacobian(st$oos_y, trans, sc)
    X_oos <- cbind(1, l_oos, if (bolus) st$oos_xreg)
    r_all <- z_oos - as.vector(X_oos %*% cur_post$m)
    W_all <- backsolve(cur_post$R, t(X_oos), transpose = TRUE)

    lj_orig <- rowSums(matrix(lj_oos, nrow = st$n_origins, ncol = M, byrow = TRUE))
    lpd_stage <- numeric(st$n_origins)
    a_s <- cur_post$a
    b_s <- cur_post$b
    for (i in seq_len(st$n_origins)) {
      rows_i <- ((i - 1L) * M + 1L):(i * M)
      lpd_stage[i] <- nig_msap_block_lpd(
        r_all[rows_i],
        W_all[, rows_i, drop = FALSE],
        a_s,
        b_s
      ) + lj_orig[i]
    }
    lpd_list[[s_idx]] <- lpd_stage
    pid_list[[s_idx]] <- st$patient_id
  }

  list(eligible = eligible, reason = reason, lpd = lpd_list, pid = pid_list)
}

score_msap_bayesian_setar <- function(spec, ctx) {
  design <- ctx$design
  M <- ctx$M
  orders <- c(as.integer(spec$p1), as.integer(spec$p2), as.integer(spec$p3))
  max_p <- max(orders)
  trans <- spec$transformation
  sc <- lfo_scale(trans, spec$scale)
  bolus <- isTRUE(spec$bolus_spline)
  n_xreg <- if (bolus) ncol(design$xreg) else 0L

  resp_z <- transform_glucose(design$response, trans, sc)
  lags_z <- transform_glucose(design$lags[, seq_len(max_p), drop = FALSE], trans, sc)
  resp_jac <- glucose_log_jacobian(design$response, trans, sc)

  n_stages <- length(ctx$stages)
  lpd_list <- vector("list", n_stages)
  pid_list <- vector("list", n_stages)
  cur_posts <- lapply(orders, \(p_r) build_bayesian_prior(p_r, n_xreg, ctx$setar_prior_spec))
  added <- logical(length(design$tranche))
  eligible <- TRUE
  reason <- ""

  for (s_idx in seq_len(n_stages)) {
    st <- ctx$stages[[s_idx]]
    new_rows <- !added & design$tranche < st$number
    for (r in 1:3) {
      idx <- which(new_rows & ctx$design_regime == r)
      st_new <- if (length(idx)) {
        gaussian_ar_stats(
          resp_z[idx],
          lags_z[idx, seq_len(orders[r]), drop = FALSE],
          xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
        )
      } else {
        NULL
      }
      jac_new <- if (length(idx)) sum(resp_jac[idx]) else 0
      cur_posts[[r]] <- nig_posterior_from_stats(
        stats = st_new,
        prior = cur_posts[[r]],
        transformation = trans,
        scale = sc,
        log_jacobian = jac_new
      )
    }
    added[new_rows] <- TRUE
    post <- assemble_nig_velocity_setar(
      regime_posteriors = cur_posts,
      orders = orders,
      n_xreg = n_xreg,
      transformation = trans,
      scale = sc
    )
    if (!isTRUE(post$eligible)) {
      eligible <- FALSE
      reason <- paste0("stage", st$number, ":", post$failure_reason)
      break
    }

    z_oos <- transform_glucose(st$oos_y, trans, sc)
    l_oos <- transform_glucose(st$oos_lags[, seq_len(max_p), drop = FALSE], trans, sc)
    lj_oos <- glucose_log_jacobian(st$oos_y, trans, sc)

    r_all <- numeric(length(z_oos))
    W_by_r <- vector("list", 3L)
    pos_in_r <- integer(length(z_oos))
    for (r in 1:3) {
      reg_rows <- which(st$oos_regime == r)
      if (length(reg_rows)) {
        post_r <- post$regimes[[r]]
        X_r <- cbind(
          1,
          l_oos[reg_rows, seq_len(orders[r]), drop = FALSE],
          if (bolus) st$oos_xreg[reg_rows, , drop = FALSE] else NULL
        )
        r_all[reg_rows] <- z_oos[reg_rows] - as.vector(X_r %*% post_r$m)
        W_by_r[[r]] <- backsolve(post_r$R, t(X_r), transpose = TRUE)
        pos_in_r[reg_rows] <- seq_along(reg_rows)
      }
    }

    lj_orig <- rowSums(matrix(lj_oos, nrow = st$n_origins, ncol = M, byrow = TRUE))
    lpd_stage <- numeric(st$n_origins)
    a_r <- vapply(post$regimes, `[[`, numeric(1), "a")
    b_r <- vapply(post$regimes, `[[`, numeric(1), "b")

    for (i in seq_len(st$n_origins)) {
      rows_i <- ((i - 1L) * M + 1L):(i * M)
      reg_i <- st$oos_regime[rows_i]
      val <- lj_orig[i]
      for (r in 1:3) {
        sub_i <- rows_i[reg_i == r]
        if (length(sub_i)) {
          val <- val + nig_msap_block_lpd(
            r_all[sub_i],
            W_by_r[[r]][, pos_in_r[sub_i], drop = FALSE],
            a_r[r],
            b_r[r]
          )
        }
      }
      lpd_stage[i] <- val
    }
    lpd_list[[s_idx]] <- lpd_stage
    pid_list[[s_idx]] <- st$patient_id
  }

  list(eligible = eligible, reason = reason, lpd = lpd_list, pid = pid_list)
}

#' Summarize origin-level M-SAP log predictive densities
#'
#' @param lpd Numeric vector of joint M-step-ahead log predictive densities.
#' @param patient_id Character or integer vector of participant IDs matching `lpd`.
#' @param M Positive integer horizon count (`12L`).
#' @return A list with scalar micro/macro ELPD/NLPD summaries and per-patient means.
#' @export
summarize_msap_lpd <- function(lpd, patient_id, M = 12L) {
  micro_elpd <- sum(lpd)
  micro_nlpd <- -mean(lpd)
  grp <- collapse::GRP(patient_id, sort = TRUE)
  elpd_by_p <- collapse::fsum(lpd, g = grp, use.g.names = FALSE)
  n_by_p <- grp$group.sizes
  nlpd_by_p <- -elpd_by_p / n_by_p
  pat_df <- data.frame(
    patient_id = grp$groups[[1L]],
    n_origins = n_by_p,
    elpd_msap = elpd_by_p,
    nlpd_msap = nlpd_by_p,
    stringsAsFactors = FALSE
  )
  macro_nlpd <- mean(nlpd_by_p)
  list(
    n_origins = length(lpd),
    micro_elpd_msap = micro_elpd,
    micro_nlpd_msap = micro_nlpd,
    micro_nlpd_per_step = micro_nlpd / M,
    macro_nlpd_msap = macro_nlpd,
    macro_nlpd_per_step = macro_nlpd / M,
    patient_scores = pat_df
  )
}

evaluate_single_msap_candidate <- function(spec, ctx) {
  fam_base <- sub("X$", "", spec$family)
  res <- if (spec$paradigm == "Classical" && fam_base == "AR") {
    score_msap_classical_ar(spec, ctx)
  } else if (spec$paradigm == "Classical" && fam_base == "ARMA") {
    score_msap_classical_arma(spec, ctx)
  } else if (spec$paradigm == "Classical" && fam_base == "SETAR") {
    score_msap_classical_setar(spec, ctx)
  } else if (spec$paradigm == "Bayesian" && fam_base == "AR") {
    score_msap_bayesian_ar(spec, ctx)
  } else if (spec$paradigm == "Bayesian" && fam_base == "SETAR") {
    score_msap_bayesian_setar(spec, ctx)
  } else {
    cli::cli_abort("Unsupported candidate class: {spec$paradigm} / {spec$family}.")
  }

  if (!isTRUE(res$eligible)) {
    return(list(
      row = cbind(
        spec,
        data.frame(
          has_insulin = isTRUE(spec$bolus_spline),
          eligible = FALSE,
          failure_reason = res$reason,
          n_origins = 0L,
          micro_elpd_msap = NA_real_,
          micro_nlpd_msap = NA_real_,
          micro_nlpd_per_step = NA_real_,
          macro_nlpd_msap = NA_real_,
          macro_nlpd_per_step = NA_real_,
          stringsAsFactors = FALSE
        )
      ),
      patient_scores = NULL
    ))
  }

  lpd_vec <- unlist(res$lpd, use.names = FALSE)
  pid_vec <- unlist(res$pid, use.names = FALSE)
  summ <- summarize_msap_lpd(lpd_vec, pid_vec, M = ctx$M)
  pat_df <- summ$patient_scores
  pat_df$model <- spec$model
  pat_df$paradigm <- spec$paradigm
  pat_df$family <- spec$family
  pat_df$has_insulin <- isTRUE(spec$bolus_spline)
  pat_df$transformation <- spec$transformation

  list(
    row = cbind(
      spec,
      data.frame(
        has_insulin = isTRUE(spec$bolus_spline),
        eligible = TRUE,
        failure_reason = "",
        n_origins = summ$n_origins,
        micro_elpd_msap = summ$micro_elpd_msap,
        micro_nlpd_msap = summ$micro_nlpd_msap,
        micro_nlpd_per_step = summ$micro_nlpd_per_step,
        macro_nlpd_msap = summ$macro_nlpd_msap,
        macro_nlpd_per_step = summ$macro_nlpd_per_step,
        stringsAsFactors = FALSE
      )
    ),
    patient_scores = pat_df
  )
}

evaluate_msap_chunk_worker <- function(chunk_specs) {
  ctx <- base::get("msap_shared_context", envir = base::globalenv(), inherits = FALSE)
  eval_fn <- utils::getFromNamespace("evaluate_single_msap_candidate", "cgmforecast")
  base::lapply(base::seq_len(base::nrow(chunk_specs)), function(i) {
    eval_fn(chunk_specs[i, , drop = FALSE], ctx)
  })
}

#' Evaluate all 2,196 classical and conjugate Bayesian candidates via M = 12-SAP
#'
#' @param frozen_data Frozen ReplaceBG training cohort data frame.
#' @param repl_cfg Replication config list.
#' @param ar_prior_spec Validated NIG prior settings for AR/X.
#' @param setar_prior_spec Validated NIG prior settings for Velocity-SETAR/X.
#' @param workers Positive integer worker count (`mirai` when `> 1`).
#' @param profile_dir Directory containing frozen `profiles.csv` files.
#' @param block_steps Expanding-prefix validation block size (default `72L`).
#' @param include_bayesian Logical; whether to evaluate Bayesian NIG models.
#' @param profile_files Optional named list overriding `profiles.csv` paths.
#' @param M Horizon block size (`12L` = 1 hour).
#' @param setar_thresholds Length-two increasing velocity cutoffs (default `c(-2, 2)`).
#' @param setar_shared_tail_order Logical; if `TRUE`, tie `p3 = p2` across
#'   declining and rising regimes (`SETAR(p1,p2)` / `SETARX(p1,p2)`).
#' @return A list with `selection`, `selected`, `patient_scores`, and `elapsed_seconds`.
#' @export
evaluate_replacebg_msap_1h <- function(
  frozen_data,
  repl_cfg,
  ar_prior_spec = NULL,
  setar_prior_spec = NULL,
  workers = 20L,
  profile_dir = "outputs",
  block_steps = 72L,
  include_bayesian = TRUE,
  profile_files = NULL,
  M = 12L,
  setar_thresholds = c(-2, 2),
  setar_shared_tail_order = FALSE
) {
  t0 <- proc.time()[["elapsed"]]
  workers <- check_step_count(workers, "workers", 1L)
  check_step_count(block_steps, "block_steps", 1L)
  ctx <- prepare_msap_context(
    frozen_data = frozen_data,
    repl_cfg = repl_cfg,
    ar_prior_spec = ar_prior_spec,
    setar_prior_spec = setar_prior_spec,
    block_steps = as.integer(block_steps),
    M = M,
    setar_thresholds = setar_thresholds
  )
  specs <- build_msap_specifications(
    profile_dir = profile_dir,
    include_bayesian = include_bayesian,
    profile_files = profile_files,
    setar_shared_tail_order = setar_shared_tail_order
  )

  if (workers == 1L) {
    raw_res <- lapply(seq_len(nrow(specs)), function(i) {
      evaluate_single_msap_candidate(specs[i, , drop = FALSE], ctx)
    })
  } else {
    n_spec <- nrow(specs)
    eff_workers <- min(workers, n_spec)
    # Round-robin modulo assignment balances heavy ARMA/SETAR models evenly across workers.
    chunk_ids <- (seq_len(n_spec) - 1L) %% eff_workers + 1L
    chunks <- lapply(seq_len(eff_workers), function(w) {
      specs[chunk_ids == w, , drop = FALSE]
    })

    project <- normalizePath(".", mustWork = TRUE)
    lib_paths <- .libPaths()
    compute <- basename(tempfile("cgm-msap-"))

    raw_chunks <- with(
      mirai::daemons(eff_workers, dispatcher = TRUE, .compute = compute),
      {
        prep <- mirai::everywhere(
          {
            .libPaths(lib_paths)
            Sys.setenv(
              OMP_NUM_THREADS = "1",
              OPENBLAS_NUM_THREADS = "1",
              STAN_NUM_THREADS = "1"
            )
            pkgload::load_all(project, quiet = TRUE)
            data.table::setDTthreads(1L)
            invisible(TRUE)
          },
          project = project,
          lib_paths = lib_paths,
          msap_shared_context = ctx,
          .min = eff_workers,
          .compute = compute
        )
        check_lfo_worker_results(prep[], call = rlang::caller_env())
        worker_fn <- utils::removeSource(evaluate_msap_chunk_worker)
        environment(worker_fn) <- baseenv()
        tasks <- mirai::mirai_map(chunks, worker_fn, .compute = compute)
        tasks[mirai::.stop]
      }
    )
    raw_res <- unlist(raw_chunks, recursive = FALSE)
  }

  selection <- as.data.frame(data.table::rbindlist(lapply(raw_res, `[[`, "row")))
  elig <- selection[selection$eligible, , drop = FALSE]
  if (!nrow(elig)) {
    stop("No eligible M-SAP candidates.", call. = FALSE)
  }

  # Select 1 Micro-NLPD (Max-ELPD) winner per (paradigm, family, has_insulin), plus Macro winner flag.
  group_key <- paste(elig$paradigm, elig$family, elig$has_insulin, sep = "|")
  winners_list <- lapply(split(seq_len(nrow(elig)), group_key), function(idx) {
    sub <- elig[idx, , drop = FALSE]
    micro_best <- sub[which.min(sub$micro_nlpd_msap), , drop = FALSE]
    macro_best <- sub[which.min(sub$macro_nlpd_msap), , drop = FALSE]
    micro_best$macro_winner_model <- macro_best$model[1L]
    micro_best$macro_winner_same <- identical(micro_best$model[1L], macro_best$model[1L])
    micro_best
  })
  selected <- as.data.frame(data.table::rbindlist(winners_list))
  selected <- selected[
    order(selected$has_insulin, selected$paradigm, selected$family),
    ,
    drop = FALSE
  ]
  rownames(selected) <- NULL

  win_models <- unique(paste(selected$paradigm, selected$model, sep = "|"))
  keep_idx <- which(paste(selection$paradigm, selection$model, sep = "|") %in% win_models)
  pat_list <- purrr::compact(lapply(raw_res[keep_idx], `[[`, "patient_scores"))
  patient_scores <- if (length(pat_list)) {
    as.data.frame(data.table::rbindlist(pat_list))
  } else {
    data.frame()
  }

  elapsed <- proc.time()[["elapsed"]] - t0
  list(
    selection = selection,
    selected = selected,
    patient_scores = patient_scores,
    elapsed_seconds = as.numeric(elapsed)
  )
}
