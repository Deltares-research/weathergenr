# Simulate synthetic series with Wavelet Autoregressive Modeling (WARM)

Generates n_sim synthetic realizations of length n.

Two operating modes are supported.

Component mode (n \>= bypass_n)

- Each wavelet component is centered.

- A stationary non seasonal ARMA(p,q) model is fit once per component
  using a grid search over p in 0..max_p and q in 0..max_q with AIC
  selection.

- Simulations are generated from the selected ARMA model using a fixed
  simulator (no S3 simulate dispatch).

- Component means are re added and components are summed.

- If fitting fails for a component, a block bootstrap fallback is used
  for that component only.

Bypass mode (n \< bypass_n)

- Component simulation is skipped.

- A stationary non seasonal ARMA(p,q) model is fit to the original
  series and simulated directly.

- If fitting fails, a block bootstrap fallback is used.

## Usage

``` r
simulate_warm(
  components = NULL,
  n = NULL,
  n_sim = 1000,
  seed = NULL,
  series_obs = NULL,
  bypass_n = 15L,
  match_variance = TRUE,
  var_tol = 0.1,
  check_diagnostics = FALSE,
  verbose = TRUE
)
```

## Arguments

- components:

  Matrix, data.frame, or list of numeric vectors. Wavelet components. In
  component mode, each component must have length n. In bypass mode,
  components are only used to reconstruct the original series if
  series_obs is not provided.

- n:

  Integer. Length of each simulated series.

- n_sim:

  Integer. Number of realizations to generate. Default is 1000.

- seed:

  Optional integer. Base RNG seed for reproducibility.

- series_obs:

  Optional numeric vector. Observed original series. Provide this in
  bypass mode to avoid reconstructing the series from components.

- bypass_n:

  Integer. Threshold for bypass mode: observed series shorter than this
  skip component simulation. Default is 15.

- match_variance:

  Logical. If TRUE, rescale simulated outputs to match observed standard
  deviation when relative mismatch exceeds var_tol.

- var_tol:

  Numeric in `[0, 1]`. Relative standard deviation tolerance.

- check_diagnostics:

  Logical. If TRUE, runs a Ljung Box test on ARMA residuals and warns
  when residual autocorrelation remains. In component mode, also warns
  when pre-correction aggregate variance mismatch is large.

- verbose:

  Logical. If TRUE, prints informational messages.

## Value

Numeric matrix with dimension n by n_sim. Each column is a simulated
realization.

## Details

ARMA configuration

- Non seasonal: seasonal terms are not considered.

- Stationary: fits enforce stationarity constraints via parameter
  transforms.

- No drift and no mean: include.mean is FALSE. The code centers series
  before fitting and re adds the observed mean after simulation.

Cross-component covariance correction (component mode only) MODWT MRA
components are additive but not orthogonal; fitting independent ARMAs
and summing inflates ensemble variance when cross-component covariances
are non-zero. Two tiers of correction are applied.

- Tier 2 (symmetric whitening): when \>= 2 variable components are
  ARMA-viable and the component covariance matrix is well-conditioned
  (condition number \< 1e6), components are whitened via X %\*%
  \\S^{-1/2}\\ where S = cov(X), ARMA is fit to the whitened series, and
  simulations are re-correlated by multiplying back by \\S^{1/2}\\
  before summing.

  The symmetric square root is used rather than a Cholesky factor
  because a triangular factor whitens sequentially: the first component
  passes through scaled, the last is a mixture of all of them, so the
  fitted models depend on the order the components happen to be listed
  in. That order is a naming convention (D1..DJ, SJ), not a property of
  the data. \\S^{-1/2}\\ is permutation-equivariant, so relabelling the
  components leaves the simulated series unchanged, and it is the
  whitening that stays closest to the original components – each
  whitened series still corresponds to its own scale rather than to a
  running mixture.

- Tier 1 (aggregate): after summing, the total simulated series is
  rescaled to match the observed total standard deviation when the
  relative mismatch exceeds var_tol. Applied in both the Tier 2 path (as
  a safety check) and the fallback path (as the primary correction).

Fallback logic

- If any variable component fails the ARMA viability pre-scan, Tier 2 is
  skipped and per-component variance matching is applied instead.

- If the covariance matrix is ill-conditioned, Tier 2 is skipped; Tier 1
  remains active.

- In bypass mode, fallback is applied to the whole series (block
  bootstrap).
