"""GPU-accelerated AR-HMM inference engine for greta and float64 PSIS filtering."""

from __future__ import annotations

import numpy as np
import tensorflow as tf
import tensorflow_probability as tfp


_LOG_SQRT_2PI = 0.91893853320467274178


def configure_gpu(memory_limit_mib: int = 1350) -> dict:
    """Configure TensorFlow GPU memory ceiling and disable TF32 rounding."""
    tf.config.experimental.enable_tensor_float_32_execution(False)
    gpus = tf.config.list_physical_devices("GPU")
    configured = False
    if gpus and memory_limit_mib is not None and int(memory_limit_mib) > 0:
        try:
            tf.config.set_logical_device_configuration(
                gpus[0],
                [
                    tf.config.LogicalDeviceConfiguration(
                        memory_limit=int(memory_limit_mib)
                    )
                ],
            )
            configured = True
        except RuntimeError:
            configured = False
    return {
        "gpu_available": bool(gpus),
        "n_gpus": len(gpus),
        "memory_limit_mib": int(memory_limit_mib) if memory_limit_mib else 0,
        "logical_limit_applied": configured,
    }


def build_ar_hmm_constants(
    y_np,
    x_qr_np,
    seg_starts_np,
    seg_ends_np,
    log_jac_sum: float = 0.0,
    dtype=tf.float32,
) -> dict:
    """Upload immutable sequence tensors once to TF device memory."""
    y_arr = np.asarray(y_np, dtype=np.float32 if dtype == tf.float32 else np.float64).ravel()
    x_arr = np.asarray(x_qr_np, dtype=np.float32 if dtype == tf.float32 else np.float64)
    starts = np.atleast_1d(np.asarray(seg_starts_np, dtype=np.int32)).ravel()
    ends = np.atleast_1d(np.asarray(seg_ends_np, dtype=np.int32)).ravel()

    n_obs = int(y_arr.shape[0])
    start_mask = np.zeros(n_obs, dtype=bool)
    start_mask[starts] = True

    return {
        "y_tf": tf.constant(y_arr, dtype=dtype),
        "x_qr_tf": tf.constant(x_arr, dtype=dtype),
        "seg_start_mask_tf": tf.constant(start_mask, dtype=tf.bool),
        "seg_end_idx_tf": tf.constant(ends, dtype=tf.int32),
        "jac_sum_tf": tf.constant(float(log_jac_sum), dtype=dtype),
        "n_obs": n_obs,
        "n_segs": int(starts.shape[0]),
        "dtype": dtype,
    }


def _scan_combine(a, b):
    """Associative segmented log-semiring transition matrix operator."""
    ma, ca, ra = a
    mb, cb, rb = b
    # ma, mb: [..., K, K], normalized <= 0; logsumexp over inner state axis
    raw = tf.reduce_logsumexp(
        ma[..., :, :, tf.newaxis] + mb[..., tf.newaxis, :, :],
        axis=-2,
    )
    cloc = tf.stop_gradient(tf.reduce_max(raw, axis=(-2, -1), keepdims=True))
    mn = raw - cloc
    cn = ca + cb + tf.squeeze(cloc, axis=(-2, -1))
    rb_mat = rb[..., tf.newaxis, tf.newaxis]
    m_out = tf.where(rb_mat, mb, mn)
    c_out = tf.where(rb, cb, cn)
    r_out = tf.math.logical_or(ra, rb)
    return (m_out, c_out, r_out)


def ar_hmm_loglik_tf(beta_q, sigma, p_mat, pi0, constants: dict):
    """Compute exact segmented AR-HMM log-likelihood across a parameter batch."""
    dtype = constants["dtype"]
    y_tf = constants["y_tf"]
    x_qr_tf = constants["x_qr_tf"]
    seg_start_mask_tf = constants["seg_start_mask_tf"]
    seg_end_idx_tf = constants["seg_end_idx_tf"]
    jac_sum_tf = constants["jac_sum_tf"]

    beta_q = tf.cast(beta_q, dtype)
    sigma = tf.cast(sigma, dtype)
    p_mat = tf.cast(p_mat, dtype)
    pi0 = tf.cast(pi0, dtype)

    if sigma.shape.rank == 3:
        sigma = tf.squeeze(sigma, axis=-1)
    if pi0.shape.rank == 3:
        pi0 = tf.squeeze(pi0, axis=-1)
    if beta_q.shape.rank == 2:
        beta_q = beta_q[..., tf.newaxis]

    b_sz = tf.shape(beta_q)[0]
    d_dim = tf.shape(beta_q)[1]
    k_states = tf.shape(beta_q)[2]
    n_obs = tf.shape(x_qr_tf)[0]

    # Single GEMM: [N, d] x [d, B*K] -> [B, N, K]
    beta_flat = tf.reshape(tf.transpose(beta_q, [1, 0, 2]), [d_dim, b_sz * k_states])
    mu_flat = tf.matmul(x_qr_tf, beta_flat)
    mu = tf.transpose(tf.reshape(mu_flat, [n_obs, b_sz, k_states]), [1, 0, 2])

    sigma_b = sigma[:, tf.newaxis, :]
    z = (y_tf[tf.newaxis, :, tf.newaxis] - mu) / sigma_b
    emit = (
        tf.constant(-_LOG_SQRT_2PI, dtype=dtype)
        - tf.math.log(sigma_b)
        - tf.constant(0.5, dtype=dtype) * tf.math.square(z)
    )

    eps = tf.constant(1e-30, dtype=dtype)
    log_p = tf.math.log(tf.maximum(p_mat, eps))
    log_pi0 = tf.math.log(tf.maximum(pi0, eps))

    step_trans = log_p[:, tf.newaxis, :, :] + emit[:, :, tf.newaxis, :]
    start_vec = log_pi0[:, tf.newaxis, :] + emit
    step_start = tf.broadcast_to(start_vec[:, :, tf.newaxis, :], tf.shape(step_trans))

    m_init = tf.where(
        seg_start_mask_tf[tf.newaxis, :, tf.newaxis, tf.newaxis],
        step_start,
        step_trans,
    )
    c_init = tf.stop_gradient(tf.reduce_max(m_init, axis=(-2, -1), keepdims=True))
    m_norm = m_init - c_init
    c_norm = tf.squeeze(c_init, axis=(-2, -1))
    r_init = tf.broadcast_to(seg_start_mask_tf[tf.newaxis, :], tf.shape(c_norm))

    m_scan, c_scan, _ = tfp.math.scan_associative(
        _scan_combine,
        (m_norm, c_norm, r_init),
        axis=1,
    )

    m_end = tf.gather(m_scan, seg_end_idx_tf, axis=1)[:, :, 0, :]
    c_end = tf.gather(c_scan, seg_end_idx_tf, axis=1)[:, :, tf.newaxis]
    seg_ll = tf.reduce_logsumexp(m_end + c_end, axis=-1)
    return tf.reduce_sum(seg_ll, axis=-1) + jac_sum_tf


def make_ar_hmm_engine(
    lp_raw_fn,
    n_free: int,
    hess_batch_size: int = 4,
    hess_eps: float = 5e-3,
):
    """Create compiled XLA functions for MAP, Hessian preconditioning, and HMC."""
    d_free = int(n_free)
    b_hess = int(hess_batch_size)
    eps_fd = float(hess_eps)

    def neg_lp_and_grad(x):
        with tf.GradientTape() as tape:
            tape.watch(x)
            val = -tf.squeeze(lp_raw_fn(x[tf.newaxis, :]), axis=0)
        grad = tape.gradient(val, x)
        return val, grad

    @tf.function(
        input_signature=[tf.TensorSpec(shape=[d_free], dtype=tf.float32)],
        jit_compile=True,
    )
    def run_lbfgs(x_init):
        res = tfp.optimizer.lbfgs_minimize(
            neg_lp_and_grad,
            initial_position=x_init,
            tolerance=1e-4,
            x_tolerance=1e-4,
            f_relative_tolerance=1e-6,
            max_iterations=200,
            num_correction_pairs=15,
        )
        return res.position, res.objective_value, res.converged, res.num_iterations

    @tf.function(
        input_signature=[tf.TensorSpec(shape=[b_hess, d_free], dtype=tf.float32)],
        jit_compile=True,
    )
    def batch_neg_grad(x_batch):
        with tf.GradientTape() as tape:
            tape.watch(x_batch)
            neg_sum = -tf.reduce_sum(lp_raw_fn(x_batch))
        return tape.gradient(neg_sum, x_batch)

    def map_free_state(x_inits_np):
        x_inits = np.asarray(x_inits_np, dtype=np.float32)
        if x_inits.ndim == 1:
            x_inits = x_inits[np.newaxis, :]
        best_pos = None
        best_val = np.inf
        best_conv = False
        best_iters = 0
        all_vals = []
        for idx in range(x_inits.shape[0]):
            pos_tf, val_tf, conv_tf, it_tf = run_lbfgs(
                tf.constant(x_inits[idx], dtype=tf.float32)
            )
            val = float(val_tf.numpy())
            pos = np.asarray(pos_tf.numpy(), dtype=np.float64)
            all_vals.append(val)
            if np.isfinite(val) and np.all(np.isfinite(pos)) and val < best_val:
                best_val = val
                best_pos = pos
                best_conv = bool(conv_tf.numpy())
                best_iters = int(it_tf.numpy())
        if best_pos is None:
            raise RuntimeError("All MAP L-BFGS initializations produced non-finite values.")
        return {
            "x_map": best_pos,
            "neg_lp_map": float(best_val),
            "converged": best_conv,
            "num_iterations": best_iters,
            "restart_neg_lps": all_vals,
        }

    def compute_hessian_preconditioner(x_map_np, min_eig: float = 1.0):
        x_map = np.asarray(x_map_np, dtype=np.float64).ravel()
        steps = eps_fd * np.maximum(1.0, np.abs(x_map))

        perturb_list = []
        for j in range(d_free):
            xp = x_map.copy()
            xm = x_map.copy()
            xp[j] += steps[j]
            xm[j] -= steps[j]
            perturb_list.append(xp)
            perturb_list.append(xm)

        n_eval = len(perturb_list)
        grads_out = np.zeros((n_eval, d_free), dtype=np.float64)
        for start in range(0, n_eval, b_hess):
            end = min(start + b_hess, n_eval)
            chunk = np.zeros((b_hess, d_free), dtype=np.float32)
            chunk[: end - start, :] = np.asarray(perturb_list[start:end], dtype=np.float32)
            g_chunk = batch_neg_grad(tf.constant(chunk, dtype=tf.float32)).numpy()
            grads_out[start:end, :] = np.asarray(g_chunk[: end - start, :], dtype=np.float64)

        hess = np.zeros((d_free, d_free), dtype=np.float64)
        for j in range(d_free):
            gp = grads_out[2 * j]
            gm = grads_out[2 * j + 1]
            hess[:, j] = (gp - gm) / (2.0 * steps[j])

        asym_rel = float(
            np.max(np.abs(hess - hess.T)) / max(1.0, np.max(np.abs(hess)))
        )
        hess_sym = 0.5 * (hess + hess.T)
        eigvals, eigvecs = np.linalg.eigh(hess_sym)
        eigvals_safe = np.maximum(eigvals, float(min_eig))
        l_cov = eigvecs @ np.diag(1.0 / np.sqrt(eigvals_safe))
        return {
            "l_cov": l_cov,
            "eigvals_raw": eigvals,
            "eigvals_clamped": eigvals_safe,
            "hess_asym_rel": asym_rel,
        }

    def run_xla_hmc_dense(
        x_map_np,
        l_cov_np,
        n_chains: int = 4,
        num_burnin: int = 200,
        num_results: int = 250,
        num_leapfrog_steps: int = 10,
        init_step_size: float = 0.25,
        target_accept: float = 0.75,
        init_jitter_sd: float = 0.05,
        seed: int = 42,
    ):
        n_c = int(n_chains)
        n_burn = int(num_burnin)
        n_res = int(num_results)
        n_leap = int(num_leapfrog_steps)

        x_map_tf = tf.constant(np.asarray(x_map_np, dtype=np.float32), dtype=tf.float32)
        l_cov_t_tf = tf.constant(np.asarray(l_cov_np, dtype=np.float32).T, dtype=tf.float32)

        rng = np.random.default_rng(int(seed))
        z_init = rng.normal(0.0, float(init_jitter_sd), size=(n_c, d_free)).astype(
            np.float32
        )
        z_init_tf = tf.constant(z_init, dtype=tf.float32)

        def target_log_prob_z(z):
            x = x_map_tf[tf.newaxis, :] + tf.matmul(z, l_cov_t_tf)
            return lp_raw_fn(x)

        @tf.function(jit_compile=True)
        def sample_hmc():
            hmc = tfp.mcmc.HamiltonianMonteCarlo(
                target_log_prob_fn=target_log_prob_z,
                step_size=tf.constant(float(init_step_size), dtype=tf.float32),
                num_leapfrog_steps=n_leap,
            )
            adaptive = tfp.mcmc.DualAveragingStepSizeAdaptation(
                inner_kernel=hmc,
                num_adaptation_steps=int(0.8 * n_burn),
                target_accept_prob=float(target_accept),
            )

            def trace_fn(_, pkr):
                inner = pkr.inner_results
                return (
                    inner.is_accepted,
                    pkr.new_step_size,
                    inner.log_accept_ratio,
                    inner.accepted_results.target_log_prob,
                )

            states, trace = tfp.mcmc.sample_chain(
                num_results=n_res,
                num_burnin_steps=n_burn,
                current_state=z_init_tf,
                kernel=adaptive,
                trace_fn=trace_fn,
                seed=tf.constant([int(seed), int(seed) + 101], dtype=tf.int32),
            )
            x_states = x_map_tf[tf.newaxis, tf.newaxis, :] + tf.einsum(
                "rcd,de->rce", states, l_cov_t_tf
            )
            return x_states, trace

        x_samples_tf, trace = sample_hmc()
        is_acc, step_sz, log_ar, target_lp = trace
        x_samples = np.asarray(x_samples_tf.numpy(), dtype=np.float32)
        acc_arr = np.asarray(is_acc.numpy(), dtype=bool)
        step_arr = np.asarray(step_sz.numpy(), dtype=np.float64)
        log_ar_arr = np.asarray(log_ar.numpy(), dtype=np.float64)
        lp_arr = np.asarray(target_lp.numpy(), dtype=np.float64)

        div_mask = (~np.isfinite(log_ar_arr)) | (log_ar_arr < -500.0)
        return {
            "x_samples": x_samples,  # [num_results, n_chains, D]
            "accept_rate": float(np.mean(acc_arr)),
            "final_step_size": float(step_arr[-1]) if step_arr.ndim == 1 else float(np.mean(step_arr[-1])),
            "n_divergent": int(np.sum(div_mask)),
            "lp_samples": lp_arr,  # [num_results, n_chains]
        }

    return {
        "map_free_state": map_free_state,
        "compute_hessian_preconditioner": compute_hessian_preconditioner,
        "run_xla_hmc_dense": run_xla_hmc_dense,
    }


def _logsumexp_2d_axis1(arr: np.ndarray) -> np.ndarray:
    """Numerically stable float64 logsumexp along axis=1 for 2D arrays [S, K]."""
    m = np.max(arr, axis=1, keepdims=True)
    return m[:, 0] + np.log(np.sum(np.exp(arr - m), axis=1))


def filter_ar_hmm_fp64(
    y_np,
    x_np,
    log_jac_np,
    beta_np,
    sigma_np,
    p_np,
    pi0_np,
    seg_starts_np,
    seg_ends_np,
    run_segs_np,
    run_start_rows_np,
    run_end_rows_np,
    eval_rows_np=None,
    init_log_alpha_np=None,
) -> dict:
    """Exact float64 forward filter across contiguous segment runs for all MCMC draws."""
    y = np.asarray(y_np, dtype=np.float64).ravel()
    x = np.asarray(x_np, dtype=np.float64)
    if log_jac_np is None:
        log_jac = np.zeros_like(y, dtype=np.float64)
    else:
        log_jac = np.asarray(log_jac_np, dtype=np.float64).ravel()

    beta = np.asarray(beta_np, dtype=np.float64)
    sigma = np.asarray(sigma_np, dtype=np.float64)
    p_mat = np.asarray(p_np, dtype=np.float64)
    pi0 = np.asarray(pi0_np, dtype=np.float64)

    seg_starts = np.atleast_1d(np.asarray(seg_starts_np, dtype=np.int32)).ravel()
    seg_ends = np.atleast_1d(np.asarray(seg_ends_np, dtype=np.int32)).ravel()
    run_segs = (
        np.atleast_1d(np.asarray(run_segs_np, dtype=np.int32)).ravel()
        if run_segs_np is not None
        else np.empty(0, dtype=np.int32)
    )
    run_starts = (
        np.atleast_1d(np.asarray(run_start_rows_np, dtype=np.int32)).ravel()
        if run_start_rows_np is not None
        else np.empty(0, dtype=np.int32)
    )
    run_ends = (
        np.atleast_1d(np.asarray(run_end_rows_np, dtype=np.int32)).ravel()
        if run_end_rows_np is not None
        else np.empty(0, dtype=np.int32)
    )

    n_draws, _, k_states = beta.shape
    n_segs = int(seg_starts.shape[0])

    if init_log_alpha_np is None:
        log_alpha_state = np.zeros((n_segs, n_draws, k_states), dtype=np.float64)
    else:
        log_alpha_state = np.asarray(init_log_alpha_np, dtype=np.float64).copy()

    eps = 1e-300
    log_p = np.log(np.maximum(p_mat, eps))       # [S, K, K]
    log_pi0 = np.log(np.maximum(pi0, eps))       # [S, K]
    log_sigma = np.log(np.maximum(sigma, eps))   # [S, K]
    inv_sigma = 1.0 / np.maximum(sigma, eps)     # [S, K]

    eval_rows = (
        np.atleast_1d(np.asarray(eval_rows_np, dtype=np.int32)).ravel()
        if eval_rows_np is not None
        else np.empty(0, dtype=np.int32)
    )
    if eval_rows.size > 0:
        eval_pos = {int(row): idx for idx, row in enumerate(eval_rows)}
        eval_filt_probs = np.empty((int(eval_rows.size), n_draws, k_states), dtype=np.float64)
    else:
        eval_pos = {}
        eval_filt_probs = np.empty((0, n_draws, k_states), dtype=np.float64)

    n_runs = int(run_segs.shape[0])
    total_steps = int(np.sum(run_ends - run_starts + 1)) if n_runs > 0 else 0
    step_rows = np.empty(total_steps, dtype=np.int32)
    step_log_lik = np.empty((total_steps, n_draws), dtype=np.float64)

    if total_steps == 0:
        return {
            "step_rows": step_rows,
            "step_log_lik": step_log_lik,
            "eval_filt_probs": eval_filt_probs,
            "tail_log_alpha": log_alpha_state,
        }

    # Precompute beta_flat for BLAS GEMM per run slice
    d_dim = beta.shape[1]
    beta_flat = np.ascontiguousarray(
        np.transpose(beta, (1, 0, 2)).reshape(d_dim, n_draws * k_states)
    )

    out_idx = 0
    for r in range(n_runs):
        sid = int(run_segs[r])
        r0 = int(run_starts[r])
        r1 = int(run_ends[r])
        if r1 < r0:
            continue

        seg_start = int(seg_starts[sid])
        # Vectorized mean & emissions for the whole run: [L, d] @ [d, S*K]
        mu_run = (x[r0 : r1 + 1] @ beta_flat).reshape(r1 - r0 + 1, n_draws, k_states)
        z_run = (y[r0 : r1 + 1, None, None] - mu_run) * inv_sigma[None, :, :]
        emit_run = (
            -_LOG_SQRT_2PI
            - log_sigma[None, :, :]
            - 0.5 * (z_run * z_run)
            + log_jac[r0 : r1 + 1, None, None]
        )

        cur_alpha = log_alpha_state[sid]
        for offset in range(r1 - r0 + 1):
            t = r0 + offset
            if t == seg_start:
                log_pred = log_pi0
            else:
                # cur_alpha: [S, K], log_p: [S, K, K]
                # max-shifted logsumexp over previous state axis=1
                m_trans = cur_alpha[:, :, None] + log_p
                m_max = np.max(m_trans, axis=1, keepdims=True)
                log_pred = m_max[:, 0, :] + np.log(
                    np.sum(np.exp(m_trans - m_max), axis=1)
                )

            log_joint = log_pred + emit_run[offset]
            ll_t = _logsumexp_2d_axis1(log_joint)
            cur_alpha = log_joint - ll_t[:, None]

            step_rows[out_idx] = t
            step_log_lik[out_idx, :] = ll_t
            out_idx += 1

            pos = eval_pos.get(t)
            if pos is not None:
                eval_filt_probs[pos] = np.exp(cur_alpha)

        log_alpha_state[sid] = cur_alpha

    return {
        "step_rows": step_rows,
        "step_log_lik": step_log_lik,
        "eval_filt_probs": eval_filt_probs,
        "tail_log_alpha": log_alpha_state,
    }
