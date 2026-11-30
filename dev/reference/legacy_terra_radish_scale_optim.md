# Legacy terradish scale-optimization alias

Deprecated compatibility wrapper retained for older code that still
calls `terra_radish_scale_optim()`. It signals a deprecation warning and
forwards its arguments unchanged.

## Usage

``` r
terra_radish_scale_optim(...)
```

## Arguments

- ...:

  Arguments passed through the deprecated `terra_radish_scale_optim()`
  compatibility wrapper to
  [`terradish_scale_optim`](https://wpeterman.github.io/terradish/dev/reference/terradish_scale_optim.md).

## Value

An object of class `"terradish_scale_optim"`, a list with:

- par:

  The selected scale for each raster layer, in the units `scale_fun`
  uses (map units for both built-in methods). Missing when no candidate
  converged.

- value:

  The outer objective at `par`. Lower is better, whichever objective was
  used. `Inf` when no candidate converged.

- fit:

  The fitted `terradish` model at `par`, or `NULL` when no candidate
  converged. Read its conductance coefficients with
  [`coef()`](https://rdrr.io/r/stats/coef.html) the same way as any
  other fit; they are on the log-conductance scale.

- surface:

  The conductance surface built from the rasters smoothed at `par`,
  ready to pass to
  [`conductance()`](https://wpeterman.github.io/terradish/dev/reference/conductance.md)
  or [`plot()`](https://rspatial.github.io/terra/reference/plot.html),
  or `NULL` when no candidate converged.

- evaluations:

  A data frame with one row per candidate scale combination: the scale
  for each layer, the `objective` value, `aic`, `loglik`, the
  `outer_convergence` and `nuisance_convergence` codes, and `status`.
  The status is `"OK"` for a candidate that converged in both
  optimizations, a message beginning `"NONCONVERGED"` for one that did
  not, or a message beginning `"ERROR"` for one that failed to fit. Only
  `"OK"` candidates can be selected, and the others have an infinite
  `objective`. Inspect this table to see how sharply the objective
  distinguishes the scales; a flat column means the objective does not
  identify a smoothing scale within the searched range.

- search:

  The search strategy used, `"grid"` or `"coordinate"`.

- objective:

  The name of the objective minimized, `"aic"` or `"logLik"`.

- iterations, convergence:

  Number of outer iterations (candidates, for a grid search) and a code:
  `0` when the search finished with an eligible fit, `1` when the
  coordinate search reached `maxit` with an eligible fit, and `2` when
  no candidate converged.

- status:

  A sentence describing that outcome.

## See also

[`radish_compatibility`](https://wpeterman.github.io/terradish/dev/reference/radish_compatibility.md)
