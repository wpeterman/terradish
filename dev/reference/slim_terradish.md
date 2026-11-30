# Shrink a fitted model for storage

Removes components that are useful for prediction or diagnostics but can
make a fitted `terradish` object expensive to serialize. The fitted
coefficients, likelihood, Hessian, fitted response, convergence
diagnostics, and approximation metadata are retained unless explicitly
dropped.

## Usage

``` r
slim_terradish(object, drop = c("submodels", "leverage"))
```

## Arguments

- object:

  A fitted `terradish` object.

- drop:

  Character vector naming optional components to remove. Supported
  values are `"submodels"`, `"response"`, and `"leverage"`. Dropping
  `"submodels"` removes the fitted conductance and measurement-model
  closures, which usually account for most of the serialized object
  size. Dropping `"response"` also removes the response copy stored in
  the comparison contract. Dropping `"leverage"` removes the leverage
  arrays and records the removal in `leverage$status`.

## Value

A fitted `terradish` object with a `storage` element that records the
removed components and the object's size before and after slimming.

## Details

What a later operation needs decides which components you can drop:

- Retained estimates only:

  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html), parametric
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`gaussian_scale_summary`](https://wpeterman.github.io/terradish/dev/reference/gaussian_scale_summary.md),
  and the sigma plot. These work on any slim fit.

- The observed response:

  [`residuals()`](https://rdrr.io/r/stats/residuals.html), the fit and
  resistance plots, and residual permutation in
  [`simulate()`](https://rdrr.io/r/stats/simulate.html). Dropping
  `"response"` disables them.

- A checksum of the response:

  [`aic_table`](https://wpeterman.github.io/terradish/dev/reference/aic_table.md),
  and [`AIC()`](https://rdrr.io/r/stats/AIC.html) or
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) with several fits, compare
  responses through a checksum that is kept when the response is
  dropped.

- The model closures:

  [`conductance`](https://wpeterman.github.io/terradish/dev/reference/conductance.md),
  the surface and marginal plots, and
  [`gaussian_scale_profile`](https://wpeterman.github.io/terradish/dev/reference/gaussian_scale_profile.md),
  which also needs the response. Dropping `"submodels"`, the default,
  disables them.

An operation that needs a removed component stops with a condition of
class `terradish_unavailable`. Some other limits use the same class,
such as conductance prediction for a fit without resistance structure.
The condition's `operation` element names the operation, and `reason`
gives a short code such as `"missing_submodels"`, so a script can skip
it with `tryCatch(expr, terradish_unavailable = function(e) NULL)`.

Slimming is irreversible. Retain the original fit, model formula, graph,
and response when later prediction, simulation, or refitting may be
needed.

## See also

[`terradish`](https://wpeterman.github.io/terradish/dev/reference/terradish.md)
(argument `slim`),
[`terradish_inference`](https://wpeterman.github.io/terradish/dev/reference/terradish_inference.md)

Other solver settings:
[`print.terradish_setting_assessment()`](https://wpeterman.github.io/terradish/dev/reference/print.terradish_setting_assessment.md),
[`terradish_assess_settings()`](https://wpeterman.github.io/terradish/dev/reference/terradish_assess_settings.md),
[`terradish_solver_benchmark()`](https://wpeterman.github.io/terradish/dev/reference/terradish_solver_benchmark.md)

## Examples

``` r
# \donttest{
data(melip)
covariates <- c(terra::unwrap(melip.altitude),
                terra::unwrap(melip.forestcover))
coords <- terra::unwrap(melip.coords)
names(covariates) <- c("altitude", "forestcover")
# Coarsened so the example runs quickly; name layers, then scale.
covariates <- scale_covariates(terra::aggregate(covariates, fact = 3,
                                                na.rm = TRUE))
# Keep one site per raster cell (some melip sites share a cell).
keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
coords <- coords[keep]
Fst <- melip.Fst[keep, keep]
surface <- conductance_surface(covariates, coords)
fit <- terradish(Fst ~ altitude + forestcover, surface,
                 measurement_model = mlpe)
fit_slim <- slim_terradish(fit)
fit_slim$storage[c("bytes_before", "bytes_after")]
#> $bytes_before
#> [1] 1527792
#> 
#> $bytes_after
#> [1] 55800
#> 
coef(fit_slim)     # estimates, summaries, and intervals still work
#>    altitude forestcover 
#> -0.79206795 -0.09612631 
confint(fit_slim)
#>                  2.5 %     97.5 %
#> altitude    -1.0862013 -0.4979346
#> forestcover -0.4735909  0.2813383
# }
```
