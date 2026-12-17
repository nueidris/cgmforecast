"""Run from package root with the project TensorFlow/TFP environment."""
import sys
sys.path.insert(0, 'inst/python')
import tvar_gpu as m
import tensorflow as tf
import numpy as np
from scipy.stats import multivariate_normal, norm
m.set_precision("float64")
rng=np.random.default_rng(3)
n=8;p=2
x=rng.normal(size=(n,p)); y=rng.normal(size=n)
raw=np.array([[.2,.1,-.2,np.log(.7),np.log(.3),np.log(120.)]])
c=m.build_constants(y,x,[0,5]); ll, steps, means, cov=m.filter_tf(tf.constant(raw), c,True)
q={k:v.numpy() for k,v in m.natural_parameters(tf.constant(raw),p).items()}
rho=np.exp(-np.log(2)*5/q['half_life'][0]); total=0
for a,b in [(0,5),(5,8)]:
    xx=x[a:b]; k=np.arange(b-a); R=rho**np.abs(k[:,None]-k[None,:]); V=q['s'][0]**2/p*R*(xx@xx.T)+q['sigma'][0]**2*np.eye(b-a)
    total+=multivariate_normal.logpdf(y[a:b],mean=q['intercept'][0]+xx@q['phi'][0],cov=V)
assert abs(ll.numpy()[0]-total)<1e-10,(ll,total)
raw_zero=raw.copy();raw_zero[0,p+2]=-40
zero=m.filter_tf(tf.constant(raw_zero),c).numpy()[0]
expected=norm.logpdf(y,loc=q['intercept'][0]+x@q['phi'][0],scale=q['sigma'][0]).sum()
assert abs(zero-expected)<1e-10
c2=m.build_constants(np.r_[y[:4], y[4:]+100],x,[0,5]); _, step2, mean2, cov2=m.filter_tf(tf.constant(raw),c2,True)
np.testing.assert_allclose(steps.numpy()[:4],step2.numpy()[:4]);np.testing.assert_allclose(means.numpy()[:4],mean2.numpy()[:4]);np.testing.assert_allclose(cov.numpy()[:4],cov2.numpy()[:4])
# Verify analytical derivatives against independent numerical differences.
raw_tensor = tf.constant(raw)
with tf.GradientTape() as tape:
    tape.watch(raw_tensor)
    value = tf.reduce_sum(m.filter_tf(raw_tensor, c))
grad = tape.gradient(value, raw_tensor).numpy()[0]
with tf.GradientTape() as tape:
    tape.watch(raw_tensor)
    parallel_value = tf.reduce_sum(m.filter_parallel_tf(raw_tensor, c))
parallel_grad = tape.gradient(parallel_value, raw_tensor).numpy()[0]
np.testing.assert_allclose(parallel_value.numpy(), value.numpy(), atol=1e-10)
np.testing.assert_allclose(parallel_grad, grad, atol=1e-10)
fd = np.empty(raw.shape[1])
for j in range(raw.shape[1]):
    plus, minus = raw.copy(), raw.copy()
    plus[0, j] += 1e-5
    minus[0, j] -= 1e-5
    fd[j] = (m.filter_tf(tf.constant(plus), c).numpy()[0] -
             m.filter_tf(tf.constant(minus), c).numpy()[0]) / 2e-5
np.testing.assert_allclose(grad, fd, atol=1e-7, rtol=1e-6)
print('Joint Gaussian, zero drift, prefix causality and gradient PASS',flush=True)
# Compare float32 likelihoods and gradients with the float64 reference.
reference_ll = parallel_value.numpy()
reference_grad = parallel_grad.copy()
m.set_precision("float32")
c32 = m.build_constants(y, x, [0, 5])
r32 = tf.constant(raw, dtype=tf.float32)
with tf.GradientTape() as tape:
    tape.watch(r32)
    value32 = tf.reduce_sum(m.filter_parallel_tf(r32, c32))
grad32 = tape.gradient(value32, r32).numpy()[0]
np.testing.assert_allclose(value32.numpy(), reference_ll, rtol=2e-6, atol=2e-5)
np.testing.assert_allclose(grad32, reference_grad, rtol=2e-4, atol=2e-5)
print('Float32 likelihood and gradient parity PASS', flush=True)
res=m.fit_hmc(c32,0.2,n_chains=2,num_burnin=5,num_results=5,num_leapfrog_steps=2,require_gpu=False,jit_compile=True)
print('HMC PASS',res['raw_samples'].shape, res['accept_rate'],flush=True)

assert res['precision'] == 'float32' and len(res['map_candidates']) == 2
assert np.isfinite(res['raw_samples']).all()
