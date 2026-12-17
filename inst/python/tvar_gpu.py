"""Marginalized identity TV-AR likelihood and pilot HMC.

Free parameter order: intercept, unconstrained partial autocorrelations,
log residual SD, log aggregate state SD, log half-life in minutes. Data and
priors are on the standardized working scale. No participant data are loaded.
"""
from __future__ import annotations

import time

import numpy as np
import tensorflow as tf
import tensorflow_probability as tfp

DTYPE = tf.float32


def set_precision(precision="float32"):
    """Select computation precision before building constants or tracing functions."""
    global DTYPE
    if precision not in ("float32", "float64"):
        raise ValueError("precision must be float32 or float64.")
    DTYPE = tf.as_dtype(precision)
LOG_2PI = np.log(2.0 * np.pi)


def configure_gpu(memory_limit_mib=1350, require_gpu=True):
    tf.config.experimental.enable_tensor_float_32_execution(False)
    devices = tf.config.list_physical_devices('GPU')
    if require_gpu and not devices:
        raise RuntimeError('A GPU is required for this fit, but TensorFlow found none.')
    applied = False
    if devices and memory_limit_mib:
        try:
            tf.config.set_logical_device_configuration(devices[0], [
                tf.config.LogicalDeviceConfiguration(memory_limit=int(memory_limit_mib))
            ])
            applied = True
        except RuntimeError as exc:
            if require_gpu:
                raise RuntimeError('GPU memory limit could not be configured before initialization.') from exc
    return {'gpu_available': bool(devices), 'n_gpus': len(devices),
            'memory_limit_mib': int(memory_limit_mib or 0), 'logical_limit_applied': applied}


def build_constants(y, x_lags, seg_starts, interval_minutes=5.0):
    y = np.asarray(y, dtype=np.float64).reshape(-1)
    x = np.asarray(x_lags, dtype=np.float64)
    starts = np.asarray(seg_starts, dtype=np.int64).reshape(-1)
    if x.ndim != 2 or x.shape[0] != len(y) or x.shape[1] < 1 or len(y) == 0:
        raise ValueError('x_lags must be a nonempty n by p matrix matching y.')
    if (not np.isfinite(y).all() or not np.isfinite(x).all() or
        len(starts) == 0 or starts[0] != 0 or np.any(np.diff(starts) <= 0) or
        starts[-1] >= len(y) or not np.isfinite(interval_minutes) or interval_minutes <= 0):
        raise ValueError('Invalid observations, segment starts, or observation interval.')
    mask = np.zeros(len(y), dtype=bool)
    mask[starts] = True
    ends = np.r_[starts[1:], len(y)]
    lengths = ends - starts
    max_length = int(lengths.max())
    packed_y = np.zeros((max_length, len(starts)), dtype=np.float64)
    packed_x = np.zeros((max_length, len(starts), x.shape[1]), dtype=np.float64)
    active = np.zeros((max_length, len(starts)), dtype=bool)
    for j, (begin, end) in enumerate(zip(starts, ends)):
        length = end - begin
        packed_y[:length, j] = y[begin:end]
        packed_x[:length, j] = x[begin:end]
        active[:length, j] = True
    return {'packed_y': tf.constant(packed_y, DTYPE), 'packed_x': tf.constant(packed_x, DTYPE),
            'active': tf.constant(active), 'max_length': max_length, 'n_segments': len(starts),
            'y': tf.constant(y, dtype=DTYPE), 'x': tf.constant(x, dtype=DTYPE),
            'start': tf.constant(mask), 'n': len(y), 'p': x.shape[1],
            'interval_minutes': float(interval_minutes)}


def natural_parameters(raw, p):
    raw = tf.cast(tf.convert_to_tensor(raw), DTYPE)
    pacf = tf.tanh(raw[..., 1:1 + p])
    # Durbin-Levinson recursion with the usual AR convention y_t = sum phi_j y_{t-j}.
    ar = pacf[..., :1]
    for j in range(1, p):
        k = pacf[..., j:j + 1]
        ar = tf.concat([ar - k * tf.reverse(ar, axis=[-1]), k], axis=-1)
    return {'intercept': raw[..., 0], 'phi': ar,
            'sigma': tf.exp(raw[..., p + 1]), 's': tf.exp(raw[..., p + 2]),
            'half_life': tf.exp(raw[..., p + 3])}


def filter_tf(raw, constants, return_steps=False):
    """Batched Kalman likelihood; optional causal per-row scores and posterior states.

    raw shape [batch, p+4]. State starts independently at every segment.
    """
    p, n = constants['p'], constants['n']
    q = natural_parameters(raw, p)
    rho = tf.exp(-tf.constant(np.log(2.) * constants['interval_minutes'], DTYPE) / q['half_life'])
    variance = tf.square(q['s']) / tf.cast(p, DTYPE)
    eye = tf.eye(p, batch_shape=[tf.shape(raw)[0]], dtype=DTYPE)
    stationary = variance[:, None, None] * eye
    process = (1. - tf.square(rho))[:, None, None] * stationary
    mean = tf.zeros([tf.shape(raw)[0], p], DTYPE)
    cov = stationary
    ll = tf.zeros([tf.shape(raw)[0]], DTYPE)
    if return_steps:
        scores = tf.TensorArray(DTYPE, size=n)
        means = tf.TensorArray(DTYPE, size=n)
        covs = tf.TensorArray(DTYPE, size=n)
    else:
        scores = means = covs = tf.constant(0., DTYPE)

    def body(i, mean, cov, ll, scores, means, covs):
        start = constants['start'][i]
        m = tf.where(start, tf.zeros_like(mean), rho[:, None] * mean)
        v = tf.where(start, stationary, tf.square(rho)[:, None, None] * cov + process)
        x = constants['x'][i]
        vx = tf.einsum('bij,j->bi', v, x)
        innovation_var = tf.square(q['sigma']) + tf.einsum('bi,i->b', vx, x)
        err = constants['y'][i] - q['intercept'] - tf.einsum('bi,i->b', q['phi'] + m, x)
        score = -0.5 * (tf.constant(LOG_2PI, DTYPE) + tf.math.log(innovation_var) + tf.square(err) / innovation_var)
        mean_new = m + vx * (err / innovation_var)[:, None]
        cov_new = v - tf.einsum('bi,bj->bij', vx, vx) / innovation_var[:, None, None]
        cov_new = 0.5 * (cov_new + tf.transpose(cov_new, [0, 2, 1]))
        if return_steps:
            scores = scores.write(i, score)
            means = means.write(i, mean_new)
            covs = covs.write(i, cov_new)
        return i + 1, mean_new, cov_new, ll + score, scores, means, covs

    _, mean, cov, ll, scores, means, covs = tf.while_loop(
        lambda i, *_: i < n, body, (tf.constant(0), mean, cov, ll, scores, means, covs),
        parallel_iterations=1, maximum_iterations=n)
    if return_steps:
        return ll, scores.stack(), means.stack(), covs.stack()
    return ll



def filter_parallel_tf(raw, constants):
    """Marginal likelihood with independent recording segments processed in parallel."""
    p, tmax, segments = constants['p'], constants['max_length'], constants['n_segments']
    q = natural_parameters(raw, p)
    rho = tf.exp(-tf.constant(np.log(2.) * constants['interval_minutes'], DTYPE) / q['half_life'])
    variance = tf.square(q['s']) / tf.cast(p, DTYPE)
    stationary = variance[:, None, None, None] * tf.eye(p, batch_shape=[tf.shape(raw)[0], segments], dtype=DTYPE)
    process = (1. - tf.square(rho))[:, None, None, None] * stationary
    mean = tf.zeros([tf.shape(raw)[0], segments, p], DTYPE)
    ll = tf.zeros([tf.shape(raw)[0]], DTYPE)
    def body(i, mean, cov, ll):
        x = constants['packed_x'][i]
        vx = tf.einsum('bsij,sj->bsi', cov, x)
        innovation_var = tf.square(q['sigma'])[:, None] + tf.einsum('bsi,si->bs', vx, x)
        err = constants['packed_y'][i][None, :] - q['intercept'][:, None] - tf.einsum('bsi,si->bs', q['phi'][:, None, :] + mean, x)
        score = -0.5 * (tf.constant(LOG_2PI, DTYPE) + tf.math.log(innovation_var) + tf.square(err) / innovation_var)
        ll += tf.reduce_sum(tf.where(constants['active'][i][None, :], score, 0.), axis=1)
        filtered_mean = mean + vx * (err / innovation_var)[:, :, None]
        filtered_cov = cov - tf.einsum('bsi,bsj->bsij', vx, vx) / innovation_var[:, :, None, None]
        filtered_cov = 0.5 * (filtered_cov + tf.transpose(filtered_cov, [0, 1, 3, 2]))
        return i + 1, rho[:, None, None] * filtered_mean, tf.square(rho)[:, None, None, None] * filtered_cov + process, ll
    _, _, _, ll = tf.while_loop(lambda i, *_: i < tmax, body, (tf.constant(0), mean, stationary, ll),
                                parallel_iterations=1, maximum_iterations=tmax)
    return ll

def make_target(constants, s_prior_scale, intercept_sd=1.0, pacf_mean=0.0, pacf_sd=0.5,
                sigma_log_mean=0.0, sigma_log_sd=1.0,
                half_life_median=120.0, half_life_log_sd=np.log(2.0)):
    """Unconstrained target; half-normal s includes the log-transform Jacobian."""
    p = constants['p']
    vals = [s_prior_scale, intercept_sd, sigma_log_sd, half_life_median, half_life_log_sd]
    pacf_mean = np.broadcast_to(np.asarray(pacf_mean, dtype=np.float64), (p,))
    pacf_sd = np.broadcast_to(np.asarray(pacf_sd, dtype=np.float64), (p,))
    if not np.isfinite(pacf_mean).all() or not np.isfinite(pacf_sd).all() or np.any(pacf_sd <= 0):
        raise ValueError('PACF prior means and scales must be finite, with positive scales.')
    if any(not np.isfinite(v) or v <= 0 for v in vals):
        raise ValueError('Prior scales and median must be finite and positive.')
    normal = tfp.distributions.Normal
    def target(raw):
        prior = normal(tf.constant(0., DTYPE), tf.constant(intercept_sd, DTYPE)).log_prob(raw[:, 0])
        prior += tf.reduce_sum(normal(tf.constant(pacf_mean, DTYPE), tf.constant(pacf_sd, DTYPE)).log_prob(raw[:, 1:p+1]), axis=-1)
        prior += normal(tf.constant(sigma_log_mean, DTYPE), tf.constant(sigma_log_sd, DTYPE)).log_prob(raw[:, p+1])
        log_s = raw[:, p+2]
        prior += tfp.distributions.HalfNormal(tf.constant(s_prior_scale, DTYPE)).log_prob(tf.exp(log_s)) + log_s
        prior += normal(tf.constant(np.log(half_life_median), DTYPE), tf.constant(half_life_log_sd, DTYPE)).log_prob(raw[:, p+3])
        return filter_parallel_tf(raw, constants) + prior
    return target


def fit_hmc(constants, s_prior_scale, n_chains=4, num_burnin=200, num_results=250,
            num_leapfrog_steps=10, init_step_size=0.2, seed=42, initial_raw=None,
            require_gpu=True, jit_compile=True, intercept_sd=1.0, pacf_mean=0.0,
            pacf_sd=0.5, sigma_log_mean=0.0, sigma_log_sd=1.0,
            half_life_median=120.0, half_life_log_sd=np.log(2.0),
            map_max_iterations=200, hessian_batch_size=4, progress=True):
    """MAP, dense local preconditioning, and parallel-chain adaptive HMC.

    configure_gpu must be called before constructing constants. require_gpu is
    checked again here so an accidental CPU fit cannot silently proceed.
    """
    if require_gpu and not tf.config.list_physical_devices('GPU'):
        raise RuntimeError('A GPU is required for this fit, but TensorFlow found none.')
    p = constants['p']; d = p + 4
    if n_chains < 1 or num_burnin < 1 or num_results < 1 or num_leapfrog_steps < 1:
        raise ValueError('Chain, warmup, draw, and leapfrog counts must be positive.')
    target = make_target(constants, s_prior_scale, intercept_sd=intercept_sd,
                         pacf_mean=pacf_mean, pacf_sd=pacf_sd,
                         sigma_log_mean=sigma_log_mean, sigma_log_sd=sigma_log_sd,
                         half_life_median=half_life_median, half_life_log_sd=half_life_log_sd)
    if initial_raw is None:
        initial_raw = np.zeros(d, dtype=np.float64)
        initial_raw[1:p + 1] = np.broadcast_to(pacf_mean, (p,))
        initial_raw[p + 1:] = [sigma_log_mean, np.log(s_prior_scale), np.log(half_life_median)]
    x0 = tf.constant(np.asarray(initial_raw, dtype=np.float64).reshape(d), DTYPE)
    # A stable AR approximation supplies a second, data-informed starting point.
    y_data = constants['y'].numpy().astype(np.float64)
    x_data = constants['x'].numpy().astype(np.float64)
    design = np.column_stack([np.ones(len(y_data)), x_data])
    coef = np.linalg.lstsq(design, y_data, rcond=None)[0]
    ar = coef[1:].copy()
    pacf = np.zeros(p)
    for j in range(p - 1, -1, -1):
        pacf[j] = np.clip(ar[j], -0.95, 0.95)
        if j:
            ar = (ar[:j] + pacf[j] * ar[:j][::-1]) / (1. - pacf[j] ** 2)
    ols_start = np.asarray(initial_raw, dtype=np.float64).copy()
    ols_start[0] = coef[0]
    ols_start[1:p + 1] = np.arctanh(pacf)
    ols_start[p + 1] = np.log(max(np.std(y_data - design @ coef), 1e-4))

    def valgrad(x):
        with tf.GradientTape() as tape:
            tape.watch(x)
            val = -target(x[None, :])[0] / tf.cast(constants['n'], DTYPE)
        return val, tape.gradient(val, x)
    @tf.function(jit_compile=jit_compile)
    def optimize(x):
        return tfp.optimizer.lbfgs_minimize(valgrad, x, max_iterations=int(map_max_iterations), tolerance=1e-6)
    if progress: print('TV-AR: MAP optimization (including compilation)', flush=True)
    t0 = time.monotonic()
    candidates = [optimize(x0), optimize(tf.constant(ols_start, DTYPE))]
    valid = [o for o in candidates if np.isfinite(o.objective_value.numpy())
             and np.isfinite(o.position.numpy()).all()]
    if not valid:
        raise RuntimeError('All MAP optimizations returned non-finite values.')
    opt = min(valid, key=lambda o: float(o.objective_value.numpy()))
    map_candidates = [{'objective': float(o.objective_value.numpy()) * constants['n'],
                       'converged': bool(o.converged.numpy()),
                       'failed': bool(o.failed.numpy()),
                       'iterations': int(o.num_iterations.numpy())} for o in candidates]
    map_seconds = time.monotonic() - t0
    if not np.isfinite(opt.objective_value.numpy()) or not np.isfinite(opt.position.numpy()).all():
        raise RuntimeError('MAP optimization returned non-finite values.')
    if progress: print('TV-AR: Hessian from batched finite-difference gradients', flush=True)
    t0 = time.monotonic()
    @tf.function(jit_compile=jit_compile)
    def batch_gradient(x):
        with tf.GradientTape() as tape:
            tape.watch(x)
            value = -tf.reduce_sum(target(x))
        return tape.gradient(value, x)
    point = opt.position.numpy()
    increments = (5e-3 if DTYPE == tf.float32 else 1e-4) * np.maximum(1., np.abs(point))
    perturb = np.repeat(point[None, :], 2 * d, axis=0)
    for j in range(d):
        perturb[2*j, j] += increments[j]
        perturb[2*j + 1, j] -= increments[j]
    batch_size = int(hessian_batch_size)
    if batch_size < 1:
        raise ValueError('hessian_batch_size must be positive.')
    gradients = np.empty_like(perturb)
    for offset in range(0, 2*d, batch_size):
        end = min(offset + batch_size, 2*d)
        chunk = np.repeat(point[None, :], batch_size, axis=0)
        chunk[:end-offset] = perturb[offset:end]
        gradients[offset:end] = batch_gradient(tf.constant(chunk, DTYPE)).numpy()[:end-offset]
    hess = ((gradients[::2] - gradients[1::2]) / (2 * increments[:, None])).T
    hessian_seconds = time.monotonic() - t0
    if not np.isfinite(hess).all():
        raise RuntimeError('Non-finite MAP Hessian.')
    eigenvalues, vectors = np.linalg.eigh((hess + hess.T) / 2.)
    factor = vectors @ np.diag(1. / np.sqrt(np.maximum(eigenvalues, 1.)))
    factor_t = tf.constant(factor.T, DTYPE)
    rng = np.random.default_rng(int(seed))
    initial_z = tf.constant(rng.normal(0., 0.05, (n_chains, d)), DTYPE)
    def transformed(z):
        return target(opt.position[None, :] + tf.matmul(z, factor_t))
    @tf.function(jit_compile=jit_compile)
    def sample():
        hmc = tfp.mcmc.HamiltonianMonteCarlo(transformed, tf.constant(init_step_size, DTYPE), num_leapfrog_steps)
        kernel = tfp.mcmc.DualAveragingStepSizeAdaptation(hmc, int(0.8 * num_burnin), target_accept_prob=0.8)
        def trace(_, kr):
            return (kr.inner_results.is_accepted, kr.inner_results.log_accept_ratio,
                    kr.inner_results.accepted_results.target_log_prob, kr.new_step_size)
        z, tr = tfp.mcmc.sample_chain(num_results, initial_z, kernel=kernel,
                                       num_burnin_steps=num_burnin, trace_fn=trace,
                                       seed=tf.constant([seed, seed + 101], tf.int32))
        return opt.position[None, None, :] + tf.einsum('rcd,de->rce', z, factor_t), tr
    if progress: print('TV-AR: adaptive HMC (including compilation)', flush=True)
    t0 = time.monotonic()
    samples, trace = sample()
    samples.numpy()  # synchronize device before timing
    hmc_seconds = time.monotonic() - t0
    if progress: print('TV-AR: HMC complete', flush=True)
    samples = samples.numpy()
    accepted, log_ratio, lp, step = [x.numpy() for x in trace]
    natural = {k: v.numpy() for k, v in natural_parameters(tf.constant(samples), p).items()}
    return {'raw_samples': samples, 'natural': natural, 'accept_rate': float(np.mean(accepted)),
            'log_accept_ratio': log_ratio, 'lp_samples': lp, 'final_step_size': float(np.mean(step[-1])),
            'n_divergent': int(np.sum(~np.isfinite(log_ratio) | (log_ratio < -500.))),
            'map_raw': opt.position.numpy(), 'map_converged': bool(opt.converged.numpy()),
            'map_iterations': int(opt.num_iterations.numpy()), 'map_candidates': map_candidates,
            'precision': DTYPE.name, 'hessian_eigenvalues': eigenvalues,
            'map_seconds': map_seconds, 'hessian_seconds': hessian_seconds, 'hmc_seconds': hmc_seconds}
