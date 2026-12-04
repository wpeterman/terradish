# Starting points behind a fit

`terradish_starts()` returns the record of the starting points a fit was
run from. `terradish_start_sets()` builds a list of starting points to
pass to the `starts` argument of
[`terradish`](https://wpeterman.github.io/terradish/reference/terradish.md).

## Usage

``` r
terradish_starts(fit)

terradish_start_sets(
  formula,
  data,
  conductance_model = loglinear_conductance,
  coefficients = NULL,
  scales = NULL
)
```

## Arguments

- fit:

  A fitted model from
  [`terradish`](https://wpeterman.github.io/terradish/reference/terradish.md).

- formula:

  A formula whose right side names the conductance terms, as in
  [`terradish`](https://wpeterman.github.io/terradish/reference/terradish.md).
  A left side is allowed and ignored.

- data:

  The `terradish_graph` the model will be fitted to.

- conductance_model:

  The conductance model factory the fit will use, for example
  [`loglinear_conductance`](https://wpeterman.github.io/terradish/reference/loglinear_conductance.md),
  [`smooth_loglinear_conductance`](https://wpeterman.github.io/terradish/reference/smooth_loglinear_conductance.md),
  or a factory made by
  [`gaussian_smoothed_loglinear_conductance`](https://wpeterman.github.io/terradish/reference/gaussian_smoothed_loglinear_conductance.md).

- coefficients:

  Optional named numeric vector of starting coefficients, one per raster
  covariate on the log-conductance scale, for example
  `c(forestcover = 0.2, altitude = -0.2)`. For a Gaussian scale model
  they become the coefficient values of every scale start. For any other
  model they define the linear predictor that the `linear_start` start
  reproduces.

- scales:

  For a model with free Gaussian scale parameters, a named list with one
  numeric vector per scale start, giving widths in map units for the
  free `sigma.<layer>` parameters in their order in
  [`coef()`](https://rdrr.io/r/stats/coef.html). Each vector must have
  at least as many values as there are free scales; extra values are
  dropped. Ignored for models without free scales.

## Value

`terradish_starts()` returns a data frame with one row per start:

- label:

  The start's name: `"default"` or `"theta"` for a fit from one start,
  or the names of `starts`.

- convergence, nuisance_convergence:

  Codes of the conductance and nuisance optimizations (0 means
  converged; `NA` when the start failed).

- loglik:

  Maximized log likelihood.

- max_abs_projected_gradient:

  Largest absolute projected gradient at the end of the conductance
  optimization.

- seconds:

  Elapsed time for the start.

- error:

  The error message for a start that failed, otherwise `""`.

- selected:

  `TRUE` for the start the fit reports.

`terradish_start_sets()` returns a named list of starts. Each element is
`NULL` (the model default) or a named numeric vector on the scale
reported by [`coef()`](https://rdrr.io/r/stats/coef.html).

## Details

A fit from one start can stop at a local optimum, especially for
Gaussian scale models, whose likelihood can have separate optima for
narrow and broad smoothing widths. Fitting from several starts and
comparing their log likelihoods shows whether the reported optimum
depends on where the optimizer began. Pass the starts to
`terradish(..., starts = )`; the fit keeps the converged start with the
highest log likelihood and records every start.

`terradish_start_sets()` always returns the model's default start first,
as a `NULL` element named `default`. It then adds:

- for a model with free Gaussian scales, one start per element of
  `scales`, with the free scales set to that element's widths and the
  coefficients set from `coefficients` when supplied;

- for any other model with `coefficients` supplied, a start named
  `linear_start`: the least-squares projection of the linear predictor
  \\\sum_v b_v x_v\\ over all graph cells onto the model's coefficient
  columns. For a log-linear model this returns `coefficients` itself;
  for a spline model it gives the spline coefficients closest to a
  straight-line response.

The coefficient values and widths are choices, not estimates, and widths
in map units only make sense for the landscape at hand. Starts that pair
a narrow width for one layer with a broad width for another, and the
reverse, approach the likelihood from different sides.

## See also

[`terradish`](https://wpeterman.github.io/terradish/reference/terradish.md)
and its `starts` argument.

Other model fitting:
[`conductance()`](https://wpeterman.github.io/terradish/reference/conductance.md),
[`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md),
[`terradish_algorithm()`](https://wpeterman.github.io/terradish/reference/terradish_algorithm.md),
[`terradish_distance()`](https://wpeterman.github.io/terradish/reference/terradish_distance.md),
[`terradish_grid()`](https://wpeterman.github.io/terradish/reference/terradish_grid.md),
[`terradish_methods`](https://wpeterman.github.io/terradish/reference/terradish_methods.md)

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

starts <- terradish_start_sets(~ forestcover + s(altitude, df = 3), surface,
  conductance_model = smooth_loglinear_conductance,
  coefficients = c(forestcover = 0.2, altitude = -0.2))
names(starts)
#> [1] "default"      "linear_start"

fit <- terradish(Fst ~ forestcover + s(altitude, df = 3), data = surface,
                 conductance_model = smooth_loglinear_conductance,
                 measurement_model = mlpe, starts = starts)
terradish_starts(fit)
#>          label convergence nuisance_convergence   loglik
#> 1      default           0                    0 1844.103
#> 2 linear_start           0                    0 1844.103
#>   max_abs_projected_gradient seconds error selected
#> 1               1.426332e-06  13.206          FALSE
#> 2               4.349790e-09  10.473           TRUE
# }
```
