# Mathematical specifications

## Implemented in this session

A trajectory key is (source, participant). A canonical usable response at time
$t$ requires a positive, finite glucose value in mg/dL, a verified native
five-minute sensor, an observed value and a unique time within its official partition. Consecutive usable
values form a segment if they are exactly 300 seconds apart within an official
partition. The intake audit applies an earlier, weaker predicate to describe
the harmonized grid. For each partition and individual it counts each unique,
finite, positive, nonduplicated CGM cell as five minutes of grid coverage.
Nominal time is the elapsed last-minus-first timestamp plus five minutes.
Patient-years use 365.25 days. Neither grid measure establishes native exposure.

An origin requires sufficient contiguous observations for the maximum AR
history, the velocity calculation, the specified MA initialization and recorded
insulin history. At $t$, AR(12) uses $Y_t$ through $Y_{t-11}$ for the next
transition. The most recent insulin record is $U_t$. Four terminal outcomes
are read separately for $h=3,6,9,12$. Eligibility requires a continuous
segment through $t+12$; all four outcomes must be in the evaluation partition.
For $v=(Y_t-Y_{t-3})/15$, the regime of the *next* transition is 2 for
$v<-2$, 3 for $v>2$, and 1 throughout the closed reference interval.

### Original glucose-specific MSE

With glucose $g$, prediction $p$, and error $e=p-g$, define $S(u)=0$ for
$u\le0$, $S(u)=1$ for $u\ge1$. For $0<u\le1/2$, set
$S(u)=(2u)^3[1-(2u)/2]$. For $1/2<u<1$, set $S(u)=1-S(1-u)$.
The loss averaged over the supplied observation–prediction pairs is

$$
e^2\left[1+1.5 S((85-g)/30)S(e/10)
             + S((g-155)/100)S(-e/20)\right].
$$

Equation (2), Table I and Appendix A give the amplitudes, widths and fourth-degree
polynomials. The printed Appendix A coordinate subtracts $2/\epsilon$ inside
the parentheses. Read literally this breaks the endpoint values, midpoint and
claimed continuity. We center at $\epsilon/2$, as required by the displayed
piecewise interval limits, Fig. 3 and the numerical cases on p. 1283. The
polynomials above express that transition in normalized coordinates. The tests
reproduce the penalties 1, 1.75 and 2.5 at $p=120$ for $g=85,70,50$, plus
interior values for both directions. This interpretation is recorded for review.
[Del Favero, Facchinetti and Cobelli (2012)](https://doi.org/10.1109/TBME.2012.2185234)

## Next estimation and prediction contracts

On each segment use $z_t=T(y_t)$ and
$z_t=c+\sum_{j=1}^p\phi_j z_{t-j}+\beta^\top x_{t-1}+\epsilon_t$,
with independent $N(0,\sigma^2)$ innovations conditional on the observed
histories. Given the common parameters, distinct trajectories contribute
independent likelihood factors. Fit pooled design rows using rank-aware QR;
for full column rank the conditional ML variance is RSS divided by the
number of fitted transitions. Check rank, condition and variance before
accepting an estimate. Cross-products permit sequential prefix updates;
verify each against QR on exactly the same transitions.

For $a>0$, softplus can be evaluated as
$\max(z,0)+a\log(1+\exp(-|z|/a))$. Its inverse is
$y+a\log(1-\exp(-y/a))$ for $y>0$. Use expm1/log1p branches as needed.
Add $-\log(1-\exp(-y/a))$ to each fitted response's latent log density.
For log-Gaussian candidates the adjustment is $-\log y$. For each candidate
profile $\log a$ on the initial training prefix, on a common response mask
throughout the profile, and store the bounds, endpoint likelihoods, optimum
and sensitivity before validation.

With fixed parameters and exogenous inputs specified by past insulin and
zero future boluses, conditional latent AR forecasts are Gaussian. For
$\psi_0=1$, $\psi_j=\sum_{k=1}^{\min(p,j)}\phi_k\psi_{j-k}$,
the forecast variance is $\sigma^2\sum_{j=0}^{h-1}\psi_j^2$.
Use the original-scale density with its Jacobian. Lognormal mean is
$\exp(m_h+v_h/2)$. Softplus means require integration. Compare both with
reproducible path simulation. For future nonlinear models, integrate
conditional densities over intermediate simulated histories in log space.

Score all candidates on matched origins with
$J=\tfrac14\sum_h(\mathrm{NLPD}_{M,h}-\mathrm{NLPD}_{\mathrm{persistence},h})$.
For each baseline calibrate the horizon-specific spread from permitted
historical errors. In each LFO stage every contributing patient's prefix
must respect that stage. Forward updating of observed histories during final
testing uses parameters frozen after the all-training refit.

The complete model roster, insulin features, constraints, calibration and event
scores, aggregation, Bayesian stages and held-out protocol are specified in
[the experimental protocol](experimental_protocol.md).

## Implemented classical Gaussian reference

The untransformed conditional Gaussian AR/X uses an intercept and centered QR.
Its mergeable statistic is the column mean and a square-root factor of the
centered augmented predictor/response matrix. For batch sizes $n_A,n_B$
and mean vectors $m_A,m_B$, QR on the stacked factors also includes the row
$\sqrt{n_A n_B/(n_A+n_B)}(m_B-m_A)$. This keeps the between-batch sum of
squares without forming or subtracting raw cross-products.

The synthetic runner starts with the configurable internal split and assigns
validation measurements to successive per-participant blocks. An origin in
block $s$ forecasts from the history at that instant. The pooled stage fit
and baseline calibration use only rows in blocks strictly before $s$ and
the initial prefix. The conditional likelihood uses a shared maximum-order
sample. The default excludes nonstationary fits after estimation by checking
the companion spectral radius against $1-10^{-10}$, and keeps fit diagnostics.
The density and intervals condition on the stage estimates. Generic ARX takes
preconstructed predictors aligned at $t-1$ for response $t$ and a deterministic
future covariate array, with the slice at step $h$ corresponding to $t+h-1$.
The synthetic runner selects an ordinary AR order and does not construct
drug-specific covariates. [Implementation and verification](session_02.md)

## Implemented transformed Gaussian reference

The log and softplus fits apply the same conditional Gaussian likelihood
to the working-scale response and lags. The original-scale likelihood
adds the log-Jacobian of the observation map once per response. Original
glucose is strictly positive for these two models. Densities, PIT and
excursion probabilities are evaluated by mapping the query glucose to
the latent scale. Predictive intervals apply the monotone inverse to
latent quantiles. The lognormal point mean uses
$\exp(\mu_h+\sigma_h^2/2)$, and the softplus point mean integrates the
response map against the latent Gaussian. Absolute and squared losses use
these original-scale predictive means.

The softplus profile is computed once for each order using the initial
conditional transitions, a common response mask and the original-scale
log-likelihood with Jacobian. Bounds are configurable. The default is
0.01 to 10 times the initial response median in mg/dL. The implementation
evaluates 25 log-spaced scales, then refines around the best eligible grid
point and checks both bounds. This is a numerical profile search with a
reported grid, finite bounds, and flatness and boundary diagnostics. It
does not assert uniqueness or a global maximum outside those bounds.
The resulting scale is fixed at every validation stage. Within each fitted
process, one fixed transformation and one set of fitted AR coefficients
supply all four horizons.
