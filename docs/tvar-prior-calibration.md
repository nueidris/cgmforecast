# Initial-prefix TV-AR prior predictive calibration

This exploratory calibration supports a provisional timing pilot, not a
clinical or posterior validation. The Stage D frozen cohort and origin
fingerprints were verified. The official test set was not read. The
60,912 initial conditional-design rows use the same maximum lag of 12 and
same segment boundaries as Stage D AR-HMM. The manifest's 51,934 paired
eligible transitions are a different sample; the fit design contains
additional rows. Initial response mean and sample SD are 155.522754 and
57.255346 mg/dL. These are frozen to standardize both responses and lags.

For orders 1 and 6, two proposed static prior families were compared. The
first PACF is tanh(N(atanh(a), sd1²)), where a is the initial-prefix AR(1)
OLS slope capped to [-0.995, 0.995]. For j >= 2, PACF j is
tanh(N(0, [sd2/sqrt(j-1)]²)); a Levinson recursion maps PACFs to a
stationary baseline. Log sigma is normal with mean log of the initial
AR(p) OLS residual root-mean-square. The original family uses standardized
intercept SD 0.10, sd1 0.45, sd2 0.25 and log sigma SD log(2). The tighter
family uses intercept SD 0.02, sd1 0.18, sd2 0.12 and log sigma SD 0.35.
Intercept and higher PACF means are zero. Log half-life in minutes is
N(log(120), log(2)²), with rho = exp(-log(2)*5/half-life). The half-normal
scale of s was 0 (static baseline), 0.02, 0.05 or 0.10. Marginal state SD per
coefficient is s/sqrt(p). Choices are proposed regularization, not clinical
estimates. Exact parameters are in `outputs/tvar-prior-calibration/priors.csv`.

Quiet histories have latest glucose 90–160 mg/dL and absolute 30-minute
change <=10 mg/dL. Excursion histories have latest glucose <70 or >180
mg/dL, or absolute 30-minute change >=30 mg/dL. Others are excluded. The
classes contain 15,224 and 25,569 histories respectively; these descriptive
labels are not diagnoses. Each cell uses 4,000 independently sampled
histories and 12-step simulations including state and observation noise,
seed 20261213. Screening requires <=1% nonfinite paths and <=10% with any
value <40 or >400 mg/dL. These are proposed working thresholds, not
established clinical limits. Rates outside 70–180 are descriptive only.

The original prior fails the quiet-history extreme bound even at s=0:
12.925% for p=1 and 13.575% for p=6. The tighter prior passes all cells
in this sample. The smallest positive tested scale, 0.02, is a conservative
provisional pilot choice: quiet/excursion extreme rates are 1.225%/2.4%
for p=1 and 0.675%/2.025% for p=6; there were no nonfinite paths. At s=0
rates were 0.375%/1.35% and 0.175%/1.475%, respectively. This screening
does not establish optimality. Sampling uncertainty, other historical
classes and alternate bounds warrant sensitivity checks.

For s scale 0.02, evaluating one-step coefficient shock SD at median s
and the median 120-minute half-life gives 0.003196 for p=1 and 0.001305
per coefficient for p=6. These are conditional reference values, not
quantiles of the joint shock distribution. The actual prior samples both s
and half-life. Aggregate results are in `predictive_checks.csv`; no fitted
posterior or forecast-score claim is made.
