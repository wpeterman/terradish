# Legacy radish plot method

Deprecated S3 method retained so legacy `"radish"` fit objects still
dispatch to
[`plot.terradish`](https://wpeterman.github.io/terradish/dev/reference/plot.terradish.md).

## Usage

``` r
# S3 method for class 'radish'
plot(x, ...)
```

## Arguments

- x:

  A fitted legacy `radish` object.

- ...:

  Additional graphical parameters.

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

## See also

[`radish_compatibility`](https://wpeterman.github.io/terradish/dev/reference/radish_compatibility.md)
