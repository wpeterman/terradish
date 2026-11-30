# Plot a fitted model: fit, surface, marginal curves, and smoothing kernels

Six plot types for objects returned by
[`terradish`](https://wpeterman.github.io/terradish/dev/reference/terradish.md).
The default type, `"marginal_response"`, and the `"surface"` and
`"marginal"` types need the graph, so call `plot(fit, data = surface)`.
`plot(fit)` alone, with neither `type` nor `data`, shows the `"fit"`
plot instead and says so in a message. A type that needs the graph and
is requested explicitly without `data` stops with an error. The `"fit"`,
`"resistance"`, and `"sigma"` types work without `data`.

- `"fit"`:

  Observed against fitted genetic response on the scale the measurement
  model fits: genetic distances, squared distances for
  [`generalized_wishart`](https://wpeterman.github.io/terradish/dev/reference/generalized_wishart.md),
  or covariances for
  [`wishart_covariance`](https://wpeterman.github.io/terradish/dev/reference/wishart_covariance.md).
  The blue line marks equality. Covariance plots center both site
  dimensions by default (see `covariance_view`).

- `"resistance"`:

  Observed genetic distance against fitted resistance distance for a
  distance-response model, with a least-squares line. It shows how
  closely the response follows the resistance geometry implied by the
  fitted conductance.

- `"surface"`:

  Fitted conductance surface with pointwise confidence limits, displayed
  in three side-by-side panels. When Wald uncertainty is unavailable,
  the estimate is drawn and the plot's `status` attribute gives the
  reason the limits are missing.

- `"marginal"`:

  Marginal association of each raster covariate with conductance. One
  covariate varies over its range, or across its levels for a
  categorical layer, while the others keep their observed values in
  every cell. For log-link models, log conductance is averaged over
  cells and exponentiated, giving the geometric mean conductance. The
  pointwise confidence band (95% by default; see `quantile`) comes from
  the delta method. Spline panels from
  [`smooth_loglinear_conductance`](https://wpeterman.github.io/terradish/dev/reference/smooth_loglinear_conductance.md)
  are shown against the original covariate named inside each `s()` term
  rather than the basis columns. Gaussian scale-aware curves are
  conditional on the fitted `sigma` values and are shown on the smoothed
  covariate scale.

- `"marginal_response"`:

  The fitted mean genetic response after setting one covariate to a
  common value in every cell, averaged over the modeled pairs or
  covariance entries. The mean uses the fitted measurement coefficients
  and any environmental terms. The bands describe uncertainty in that
  mean, not the spread of individual observations. Gaussian curves hold
  the smoothing scales fixed. In a model with a single covariate,
  conductance becomes uniform, so the curve is the `"marginal"`
  conductance curve inverted and rescaled. The plot is most informative
  when other covariates still vary across the landscape.

- `"sigma"`:

  For Gaussian scale-aware conductance models, the fitted Gaussian
  kernel against distance for each `sigma` term, with a dashed line at
  the distance containing 90% of the one-dimensional kernel mass and a
  shaded confidence interval for that distance when one is available.
  The label names the interval as a profile interval, stored by
  [`gaussian_scale_profile`](https://wpeterman.github.io/terradish/dev/reference/gaussian_scale_profile.md)
  at the same level, or a Wald interval. These distances summarize the
  smoothing kernel and are not movement or dispersal distances.

## Usage

``` r
# S3 method for class 'terradish'
plot(
  x,
  type = c("marginal_response", "fit", "surface", "marginal", "sigma", "resistance"),
  data = NULL,
  covariates = NULL,
  marginal_covariates = NULL,
  conductance_model = NULL,
  distance_per_map_unit = NULL,
  distance_unit = NULL,
  quantile = 0.95,
  n = NULL,
  support = c("none", "focal"),
  support_probs = c(0, 1),
  clamp_covariates = NULL,
  covariance_view = c("contrast", "full"),
  ...
)
```

## Arguments

- x:

  A fitted `terradish` object.

- type:

  Plot type, one of the six described above. The default is
  `"marginal_response"` when `data` is supplied and `"fit"` otherwise.

- data:

  The `terradish_graph` used when fitting `x`. Required for `"surface"`,
  `"marginal"`, and `"marginal_response"`. Surface plots and log-linear
  or spline `"marginal"` plots also accept a prediction graph, built by
  [`conductance_surface`](https://wpeterman.github.io/terradish/dev/reference/conductance_surface.md)
  from new rasters with the same layers, to map or summarize the fitted
  model on another landscape. Marginal-response plots and Gaussian
  marginal plots need the fitted graph.

- covariates:

  Optional `SpatRaster` of covariates on their **original (unscaled)**
  scale. When supplied for `type = "marginal"`, the x-axis of each panel
  is back-transformed to the original units using the corresponding
  per-layer offset and divisor. Layer names must match the covariate
  names used in the model formula. Gaussian scale-aware fits ignore
  `covariates`, with a warning, and label their axes from the scaling
  stored with the fitted rasters.

- marginal_covariates:

  Optional character vector used with `type = "marginal"` or
  `type = "marginal_response"` to plot only selected covariate panels.
  Values should usually be raw formula variable names such as
  `"altitude"`; displayed panel labels are also accepted.

- conductance_model:

  Optional conductance model factory used when fitting `x`. When
  omitted,
  [`plot()`](https://rspatial.github.io/terra/reference/plot.html) first
  tries to reuse the fitted factory and fitted design in `x`, and
  supplying that same factory gives the same result. A different factory
  is evaluated on the plotting values, so any transformation it computes
  from the data, such as standardizing a layer, is recomputed there.
  Gaussian plots use the stored smoothed covariate context.

- distance_per_map_unit:

  Optional positive scalar used by `type = "sigma"` to convert map units
  into a user-facing distance unit such as kilometers.

- distance_unit:

  Optional label used with `distance_per_map_unit` for `type = "sigma"`.

- quantile:

  Confidence level for interval bands. Default `0.95`. This is the
  quantity that [`confint()`](https://rdrr.io/r/stats/confint.html)
  calls `level`.

- n:

  Number of evaluation points for each marginal-association curve.
  Defaults to `100` for `"marginal_response"` (each point requires a
  full Laplacian solve) and `200` for `"marginal"`. Supply an explicit
  integer to override.

- support:

  Optional support constraint used for `type = "surface"`, `"marginal"`,
  and `"marginal_response"`. Use `"none"` (default) to evaluate over the
  full graph covariate domain, or `"focal"` to constrain selected
  covariates to the empirical support at focal sampling cells
  (`data$demes`).

- support_probs:

  Optional length-2 probability vector used with `support = "focal"` to
  define clamping bounds from focal-cell quantiles. The default
  `c(0, 1)` uses the focal min/max; for robust trimming, values like
  `c(0.01, 0.99)` are often useful.

- clamp_covariates:

  Optional character vector of covariate names to clamp when
  `support = "focal"`. Defaults to all numeric covariates used by each
  plot type.

- covariance_view:

  For covariance-response fit and marginal-response plots, `"contrast"`
  (default) centers both site dimensions. `"full"` uses the full fitted
  and observed covariance entries.

- ...:

  For `type = "fit"` or `"resistance"`, the base-style arguments `xlab`,
  `ylab`, `main`, `pch`, `cex`, and `col`; anything else is passed to
  the point layer
  ([`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html)).
  Ignored for the other types.

## Value

A plot object that is returned visibly so base R auto-printing works as
expected:

- `"fit"` and `"resistance"`: a `ggplot` object with one point per site
  pair, plus each site's variance for covariance responses.

- `"surface"`, `"marginal"`, `"marginal_response"`, and `"sigma"`:
  either a single `ggplot` object (one panel) or a named list of
  `ggplot` objects (multiple panels), with one plot per panel or
  covariate. A `status` attribute explains missing intervals or
  diagnostic curvature when available.

## Details

For `type = "surface"`, `"marginal"`, and `"marginal_response"`,
optional support-constrained evaluation can be requested with
`support = "focal"` to clamp selected covariates to empirical focal-site
support before prediction.

Fit and resistance plots need the observed response, and surface and
marginal plots need the fitted model closures.
[`slim_terradish`](https://wpeterman.github.io/terradish/dev/reference/slim_terradish.md)
removes the closures by default and the response on request, and the
sigma plot still works on slim fits. When a plot needs a component that
slimming removed, or the fit or graph cannot support it (a sigma plot of
a model without Gaussian scales, or a marginal-response or Gaussian plot
on a graph other than the fitted one), it stops with a condition of
class `terradish_unavailable`, described in
[`slim_terradish`](https://wpeterman.github.io/terradish/dev/reference/slim_terradish.md).
Argument errors, such as a missing `data`, are ordinary errors.

## Worked examples

[`vignette("v01-getting-started", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v01-getting-started.md),
[`vignette("v07-gaussian-scale-optimization", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v07-gaussian-scale-optimization.md),
[`vignette("v06-spline-conductance", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v06-spline-conductance.md).

## See also

[`terradish`](https://wpeterman.github.io/terradish/dev/reference/terradish.md),
[`conductance`](https://wpeterman.github.io/terradish/dev/reference/conductance.md),
[`fitted.terradish`](https://wpeterman.github.io/terradish/dev/reference/terradish_methods.md),
[`loglinear_conductance`](https://wpeterman.github.io/terradish/dev/reference/loglinear_conductance.md),
[`smooth_loglinear_conductance`](https://wpeterman.github.io/terradish/dev/reference/smooth_loglinear_conductance.md)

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

# The default type needs the graph: approximate response-scale marginal
# associations with intervals for the mean response.
plot(fit, data = surface)



# Observed and fitted genetic distances on the measurement-model scale.
# plot(fit) with no other arguments draws this plot and says so.
plot(fit, type = "fit")


# Fitted conductance surface with 95% CI (three-panel figure)
plot(fit, type = "surface", data = surface)




# Marginal-association plots. Because the layers were scaled with
# scale_covariates(), the x-axes are back-transformed to original units.
plot(fit, type = "marginal", data = surface)



# Gaussian scale-aware fits also accept type = "sigma", which draws the
# fitted smoothing kernels. The gaussian_smoothed_loglinear_conductance()
# help page runs that plot.
# }
```
