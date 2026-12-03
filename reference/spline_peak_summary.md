# Peak location and peak support for spline conductance terms

Looks for a single interior maximum in each smooth term of a
[`smooth_loglinear_conductance`](https://wpeterman.github.io/terradish/reference/smooth_loglinear_conductance.md)
fit, and checks whether that peak persists across draws from the
coefficient uncertainty.
[`summary()`](https://rspatial.github.io/terra/reference/summary.html)
calls this function with its defaults, so most users read the result as
`summary(fit)$spline_peak`.

## Usage

``` r
spline_peak_summary(
  fit,
  term = NULL,
  n_draws = 500L,
  level = 0.95,
  range = c("focal", "raster"),
  probs = c(0.05, 0.95),
  data = NULL,
  seed = NULL
)
```

## Arguments

- fit:

  A fitted model from
  [`terradish`](https://wpeterman.github.io/terradish/reference/terradish.md)
  whose conductance model is
  [`smooth_loglinear_conductance`](https://wpeterman.github.io/terradish/reference/smooth_loglinear_conductance.md).

- term:

  Optional character vector of smooth terms to summarize, given either
  as the term label (for example `"s(elevation, df = 4)"`) or as the
  covariate name (`"elevation"`). The default `NULL` summarizes every
  smooth term.

- n_draws:

  Number of draws from the approximate sampling distribution of the
  conductance coefficients. The default, 500, estimates the draw
  fraction to within about one percentage point near 0.95.

- level:

  Fraction of draws that must show a unique interior maximum before the
  peak counts as supported. The default is 0.95.

- range:

  Covariate range that the evaluation grid spans. `"focal"` (the
  default) spans the covariate values at the focal sites, the range that
  `summary(fit)$spline_monotonicity` uses. `"raster"` spans the `probs`
  quantiles of the covariate over all active cells of the graph and
  needs `data`.

- probs:

  Two increasing probabilities giving the lower and upper covariate
  quantiles for `range = "raster"`. The default `c(0.05, 0.95)` trims
  the sparsely sampled tails of the raster. Ignored when
  `range = "focal"`.

- data:

  The `terradish_graph` the model was fitted to. Needed only for
  `range = "raster"`; the function stops if it is a different graph.

- seed:

  Optional seed for the coefficient draws. When supplied, the function
  calls `set.seed(seed)` first, so the same seed gives the same draws.
  With the default `NULL`, the draws continue the current random-number
  stream, so `peak_draw_fraction` varies slightly from call to call;
  call [`set.seed()`](https://rdrr.io/r/base/Random.html) first for
  reproducible output. Either way the function advances the stream and
  does not restore its earlier state.
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  passes its own `seed` argument, which defaults to `NULL`.

## Value

A data frame with one row per smooth term and columns:

- term, variable:

  The smooth term label and its covariate.

- range, lower, upper:

  The range setting and the covariate values at the ends of the grid, in
  the units of the raster layer.

- interior_peak:

  `TRUE` when the fitted curve has a unique interior maximum.

- peak_location:

  Covariate value at the fitted maximum, or `NA` when `interior_peak` is
  `FALSE`.

- n_draws:

  Number of coefficient draws used.

- peak_draw_fraction:

  Fraction of draws whose curve has a unique interior maximum.

- peak_supported:

  `interior_peak` and `peak_draw_fraction >= level`. `NA` when the draws
  are unavailable and the fitted curve has an interior peak.

- peak_interval_lower, peak_interval_upper:

  2.5 and 97.5 percent quantiles of the maximizing covariate value
  across draws.

The data frame carries attributes `level`, and `status` when the draws
were unavailable.

## Details

Each smooth term is evaluated on a grid of 201 equally spaced covariate
values across the chosen range. The fitted curve is the term's partial
effect on log conductance, with every other term held fixed, and its
first derivative is computed exactly from the spline pieces.

A curve has an *interior peak* when its first derivative goes from
positive at one grid value to negative at the next exactly once (slopes
within \\10^{-10}\\ of zero count as neither) and its largest value is
not at either end of the grid. `peak_location` is the grid value where
the fitted curve is largest, so it is accurate to one grid step.

To measure support, the function draws `n_draws` coefficient vectors
from a multivariate normal distribution with mean `coef(fit)` and
covariance `vcov(fit)`, and applies the same interior-peak rule to the
curve from each draw. `peak_draw_fraction` is the fraction of draws with
a unique interior maximum, and a peak is *supported* when the fitted
curve has one and `peak_draw_fraction` is at least `level`.
`peak_interval_lower` and `peak_interval_upper` are the 2.5 and 97.5
percent quantiles of the covariate value that maximizes each draw's
curve, counting draws whose maximum falls at an end of the grid. A wide
interval, or one that reaches an end of the grid, means the location of
the peak is poorly determined even when its existence is supported.

The draws rely on the normal approximation behind `vcov(fit)`, and they
hold the spline basis and, for Wishart likelihoods, `nu` fixed. A
smaller `nu` widens the draws and lowers the draw fraction. When
`vcov(fit)` is unavailable or not positive definite, the function
returns the fitted-curve columns, sets the draw columns to `NA`, and
says why in a message.

A supported peak is a property of the fitted association between the
covariate and conductance within the evaluated range. It is not evidence
of a habitat optimum, and it says nothing about the curve outside that
range.

## See also

[`smooth_loglinear_conductance`](https://wpeterman.github.io/terradish/reference/smooth_loglinear_conductance.md)
for the model,
[`terradish_methods`](https://wpeterman.github.io/terradish/reference/terradish_methods.md)
for
[`summary()`](https://rspatial.github.io/terra/reference/summary.html),
and
[`vignette("v06-spline-conductance", package = "terradish")`](https://wpeterman.github.io/terradish/articles/v06-spline-conductance.md)
for a worked example.

Other inference and model comparison:
[`aic_table()`](https://wpeterman.github.io/terradish/reference/aic_table.md),
[`mlpe_response_change()`](https://wpeterman.github.io/terradish/reference/mlpe_response_change.md),
[`terradish_cv_folds()`](https://wpeterman.github.io/terradish/reference/terradish_cv_folds.md),
[`terradish_folds()`](https://wpeterman.github.io/terradish/reference/terradish_folds.md),
[`terradish_ibe_ratio()`](https://wpeterman.github.io/terradish/reference/terradish_ibe_ratio.md),
[`terradish_inference`](https://wpeterman.github.io/terradish/reference/terradish_inference.md),
[`terradish_rescale_nu()`](https://wpeterman.github.io/terradish/reference/terradish_rescale_nu.md)

## Examples

``` r
# \donttest{
data(melip)
covariates <- c(terra::unwrap(melip.altitude),
                terra::unwrap(melip.forestcover))
names(covariates) <- c("altitude", "forestcover")
covariates <- scale_covariates(covariates)
coords <- terra::unwrap(melip.coords)
keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
surface <- conductance_surface(covariates, coords[keep])
Fst <- melip.Fst[keep, keep]

fit <- terradish(Fst ~ forestcover + s(altitude, df = 3), data = surface,
                 conductance_model = smooth_loglinear_conductance,
                 measurement_model = mlpe)
spline_peak_summary(fit, seed = 1)
#>                  term variable range     lower    upper interior_peak
#> 1 s(altitude, df = 3) altitude focal -1.585496 2.746301         FALSE
#>   peak_location n_draws peak_draw_fraction peak_supported peak_interval_lower
#> 1            NA     500              0.004          FALSE           -1.585496
#>   peak_interval_upper
#> 1           -1.585496

# Evaluate between the 5th and 95th percentiles over the whole raster.
spline_peak_summary(fit, range = "raster", data = surface, seed = 1)
#>                  term variable  range     lower    upper interior_peak
#> 1 s(altitude, df = 3) altitude raster -1.427436 1.727884         FALSE
#>   peak_location n_draws peak_draw_fraction peak_supported peak_interval_lower
#> 1            NA     500              0.006          FALSE           -1.427436
#>   peak_interval_upper
#> 1           -1.427436
# }
```
