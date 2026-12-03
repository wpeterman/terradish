# Changelog

## terradish 2.0.0

- New
  [`spline_peak_summary()`](https://wpeterman.github.io/terradish/reference/spline_peak_summary.md)
  reports, for each smooth term of a
  [`smooth_loglinear_conductance()`](https://wpeterman.github.io/terradish/reference/smooth_loglinear_conductance.md)
  fit, whether the fitted curve has a single interior maximum, where it
  lies, and the fraction of 500 draws from the coefficient covariance
  whose curve also has one. A peak is supported when that fraction is at
  least 0.95.
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  reports the table as `spline_peak`, and gains `seed` for these draws.
  As elsewhere in the package, a seed is set only when you supply one.
  Without it, the draws continue the current random-number stream, so
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  of a spline fit advances that stream.
- [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md)
  gains `starts`, a list of starting points. It fits the model from
  each, returns the converged start with the highest log likelihood, and
  records every start, including any that fail. Every fit now carries
  this record, one row without `starts`, which the new
  [`terradish_starts()`](https://wpeterman.github.io/terradish/reference/terradish_starts.md)
  returns, and [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  report how many starts converged. The new
  [`terradish_start_sets()`](https://wpeterman.github.io/terradish/reference/terradish_starts.md)
  builds default, linear-predictor, and Gaussian-scale starts. Fits
  without `starts` are unchanged.
- `s(x, 3)` now means `s(x, df = 3)`. Before, an unnamed second argument
  of `s()` was silently ignored and the default of four basis columns
  was used, so models written this way now get the basis they asked for.
- The help for `nu` now says that the number of markers is a common
  working choice but not a validated effective value.
  [`?terradish`](https://wpeterman.github.io/terradish/reference/terradish.md)
  gains a section on what a fit records about its starts, convergence,
  and solves.
- [`terradish_grid()`](https://wpeterman.github.io/terradish/reference/terradish_grid.md)
  and
  [`terradish_distance()`](https://wpeterman.github.io/terradish/reference/terradish_distance.md)
  gain `theta_scale` and read Gaussian `sigma.<layer>` values in map
  units, as [`coef()`](https://rdrr.io/r/stats/coef.html) reports them.
  Grids over Gaussian scales differ from 1.1.1, which read them in
  optimizer units. Use `theta_scale = "internal"` to reproduce those
  grids. Named `theta` columns are matched to the model’s parameters.
- `plot(type = "fit")` plots the observed against the fitted genetic
  response on the scale the measurement model fits, with a line marking
  equality. For distance-response fits, the new `type = "resistance"`
  plots genetic distance against fitted resistance distance, as
  `type = "fit"` did in 1.1.1.
- Fit and marginal-response plots of covariance responses center both
  site dimensions by default, the scale the Wishart likelihood fits.
  Their values therefore differ from 1.1.1. Set
  `covariance_view = "full"` to plot the uncentered entries.
- `plot(type = "marginal_response")` bands describe uncertainty in the
  fitted mean response, and the default axis title begins “Mean fitted”.
  The bands are narrower than in 1.1.1, which also included residual
  variation. The mean includes the fitted measurement coefficients and
  any environmental terms, and the plot stops with a
  `terradish_unavailable` condition unless `data` is the fitted graph,
  covariate values included.
- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns a
  zero diagonal for `leastsquares` and `mlpe` fits, as in a distance
  response. In 1.1.1 the diagonal held the intercept. Off-diagonal
  values are unchanged.
- [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) given several fits return
  a data frame of degrees of freedom and criteria, as they do for other
  model classes. In 1.1.1 they silently returned the first fit’s value.
  They stop unless the fits share a response, likelihood family, and
  graph domain, and they give `NA` for a fit that did not converge in
  both optimizations. [`BIC()`](https://rdrr.io/r/stats/AIC.html) uses
  the number of focal sites as its sample size. For a single fit that
  did not converge, [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) warn and
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) carries a `status`
  attribute, and their values no longer carry a stray `tau` name.
- [`anova()`](https://rdrr.io/r/stats/anova.html) stops when given more
  than two fits, which 1.1.1 silently ignored, and raises a
  `terradish_unavailable` condition for slimmed fits.
- [`terradish_cv_folds()`](https://wpeterman.github.io/terradish/reference/terradish_cv_folds.md)
  checkpoints record the graph, site order, response, folds, models, and
  fitting controls, and resuming stops with a message that names
  whatever changed. The number of `cores` is not recorded, so a run can
  resume on another machine. Checkpoints written by 1.1.1 cannot be
  resumed. Start a new file or set `resume = FALSE`. The new
  `retry_failed = TRUE` reruns failed rows when resuming. Each save is
  written to a temporary file and then renamed, so an interrupted save
  cannot leave a partial checkpoint.
- [`gaussian_scale_profile()`](https://wpeterman.github.io/terradish/reference/gaussian_scale_profile.md)
  refits each profile point with the constraints and solver controls
  saved in the fit, and retries a stalled refit from its last
  coefficients or a nearby converged point. Fits created by 1.1.1 lack
  these settings and must be refit before profiling. The profile grid
  gains refit counts. A point that still fails stops the profile with a
  `terradish_unavailable` condition. The `sigma_upper` kernel-window
  warning appears once per profile instead of at every refit.
- [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md)
  reads the response where the formula was created, as
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) does, and
  otherwise where
  [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md)
  is called. It stops if the two places define the response with
  different values. Version 1.1.1 read it only where
  [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md)
  was called. Formula variables that are not raster layers may supply
  only constants, such as spline settings.
- The formula keeps its environment through
  [`terradish_grid()`](https://wpeterman.github.io/terradish/reference/terradish_grid.md),
  [`terradish_cv_folds()`](https://wpeterman.github.io/terradish/reference/terradish_cv_folds.md),
  [`terradish_scale_optim()`](https://wpeterman.github.io/terradish/reference/terradish_scale_optim.md),
  [`gaussian_scale_profile()`](https://wpeterman.github.io/terradish/reference/gaussian_scale_profile.md),
  and
  [`covariance_response_power()`](https://wpeterman.github.io/terradish/reference/covariance_response_power.md),
  so a response or constant defined inside a function works in every
  workflow.
- [`conductance_surface()`](https://wpeterman.github.io/terradish/reference/conductance_surface.md)
  gains `site_ids`. Without it, coordinate row names identify sites only
  when they are unique and are not plain row numbers, such as those left
  by subsetting or sorting a data frame. Point vectors with a known CRS
  that differs from the raster’s now stop, a warning says when only the
  points or only the rasters have a CRS, and raster layers must have
  unique names. Terra rasters do not survive
  [`saveRDS()`](https://rspatial.github.io/terra/reference/serialize.html),
  so a saved graph now gives a clear error where its raster stack is
  needed. Rebuild it with
  [`conductance_surface()`](https://wpeterman.github.io/terradish/reference/conductance_surface.md).
- [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md),
  [`terradish_grid()`](https://wpeterman.github.io/terradish/reference/terradish_grid.md),
  [`terradish_cv_folds()`](https://wpeterman.github.io/terradish/reference/terradish_cv_folds.md),
  and
  [`terradish_algorithm()`](https://wpeterman.github.io/terradish/reference/terradish_algorithm.md)
  check that site labels agree in order across the response, the graph,
  labeled endpoint covariates, and named fold vectors, and they keep the
  labels on returned matrices. Responses and endpoint covariates with
  repeated labels, such as individuals labeled by population, are
  matched by position.
- [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md)
  and
  [`check_distance_response()`](https://wpeterman.github.io/terradish/reference/check_distance_response.md)
  accept a `dist` object or a numeric Matrix object as the response.
  [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md),
  [`terradish_grid()`](https://wpeterman.github.io/terradish/reference/terradish_grid.md),
  [`terradish_cv_folds()`](https://wpeterman.github.io/terradish/reference/terradish_cv_folds.md),
  and
  [`terradish_algorithm()`](https://wpeterman.github.io/terradish/reference/terradish_algorithm.md)
  apply the same checks to the response, so they accept and reject the
  same inputs, and
  [`wishart_covariance()`](https://wpeterman.github.io/terradish/reference/wishart_covariance.md)
  and
  [`generalized_wishart()`](https://wpeterman.github.io/terradish/reference/generalized_wishart.md)
  do the same when called directly.
- [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html),
  [`conductance()`](https://wpeterman.github.io/terradish/reference/conductance.md),
  and the plots keep the point estimates when the observed information
  is singular, ill-conditioned, or indefinite. Their limits are missing,
  and a `status` attribute or `summary(fit)$inference` gives the reason.
  Conditioning is judged on the correlation scale, so changing a
  covariate’s units rescales its standard errors. A fit that did not
  converge reports its curvature as a diagnostic.
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  prints both convergence codes, says when a fit lacks its measurement
  code, and labels the conductance and nuisance uncertainty messages.
- [`terradish_ibe_ratio()`](https://wpeterman.github.io/terradish/reference/terradish_ibe_ratio.md)
  follows the same rule. With singular joint information the ratios keep
  their estimates, the intervals are missing, and the `status` attribute
  gives the reason. Ratios from a fit that did not converge are marked
  as diagnostic.
- [`conductance()`](https://wpeterman.github.io/terradish/reference/conductance.md)
  returns unit conductance with missing limits for a uniform (`~ 1`)
  fit. A fit without detectable resistance structure stops with a
  `terradish_unavailable` condition.
- `plot(type = "marginal")` and `plot(type = "marginal_response")` reuse
  the fitted design, including transforms such as
  [`scale()`](https://rspatial.github.io/terra/reference/scale.html),
  instead of recomputing it from the plotted values. Categorical layers
  get one estimate per level, the reference level without an interval of
  its own. Supplying the fitting factory as `conductance_model` gives
  the same curve, parameters at a boundary are held fixed in the bands,
  and a missing band is reported in the plot’s `status`. Gaussian plots
  label unscaled layers by name and warn that `covariates` is ignored.
- `plot(type = "surface")` can place values with the graph’s vertex
  coordinates when it was built with `saveStack = FALSE`, draws the
  estimate when its limits are unavailable, and with `support = "focal"`
  clamps only numeric layers by default.
- `plot(type = "sigma")` labels its interval as a profile or Wald
  interval and keeps levels such as 92.5% exact. Plots that the fit or
  graph cannot support, such as a sigma plot of a model without Gaussian
  scales, stop with a `terradish_unavailable` condition.
- `simulate(method = "parametric")` is implemented. It draws from the
  fitted likelihood of each built-in measurement model, including MLPE
  shared-site correlation, and Wishart draws use site contrasts and the
  fit’s `nu`. Permutations carry an `admissibility` table that flags
  draws outside the likelihood support. A custom measurement model can
  still be permuted, but its draws are not checked.
- [`simulate_covariance_response()`](https://wpeterman.github.io/terradish/reference/simulate_covariance_response.md)
  simulates a rank-deficient scale matrix on its positive-variance
  subspace and requires `nu` to be at least that rank.
- [`terradish_grid()`](https://wpeterman.github.io/terradish/reference/terradish_grid.md)
  and
  [`terradish_distance()`](https://wpeterman.github.io/terradish/reference/terradish_distance.md)
  record each candidate’s outcome (`"OK"`, `"NONCONVERGED"`, or
  `"ERROR"`, as in scale searches and power studies) and reason in a
  `status` table and gain [`print()`](https://rdrr.io/r/base/print.html)
  and
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  methods. Each candidate starts its nuisance optimization
  independently, so serial and parallel runs agree and a grid no longer
  draws from the random-number stream. `theta` can be a named vector for
  one candidate or a data frame, candidates too extreme for usable
  distances are flagged, and covariance arrays keep site labels.
  Parallel workers receive the conductance model built in your session,
  so formula constants work with `cores > 1`, and a worker that cannot
  start reports the reason for each of its candidates.
- [`terradish_scale_optim()`](https://wpeterman.github.io/terradish/reference/terradish_scale_optim.md)
  selects the best candidate that converged in both optimizations among
  all evaluations, including those inside a coordinate sweep, and its
  `evaluations` table keeps failed candidates with their convergence
  codes and reasons. A coordinate search with a built-in smoother checks
  that its scales and bounds are positive before it starts. The function
  gains a `status` message and
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  methods. When no candidate converges, it returns `convergence = 2`,
  missing `par`, and `NULL` `fit` and `surface`.
- [`covariance_response_power()`](https://wpeterman.github.io/terradish/reference/covariance_response_power.md)
  accepts a uniform candidate for likelihood comparison. Its results
  gain `likelihood_eligible`, `surface_recovery_available`,
  `interval_available`, `n_intervals`, and `coverage_given_interval`,
  which show the denominator behind each rate. The summary also counts,
  in `n_selection_complete`, the replicates in which every candidate had
  a finite criterion, so a win over a failed competitor can be told
  apart from a full comparison. Surface recovery is unavailable, not
  zero, when the generating surface is uniform.
- [`slim_terradish()`](https://wpeterman.github.io/terradish/reference/slim_terradish.md)
  keeps a checksum of the response, so slimmed fits can still be
  compared, and slimmed fits support parametric simulation, Gaussian
  scale summaries, and sigma plots. Operations that need a removed
  component stop with a `terradish_unavailable` condition, and
  `leverage$status` records leverage removed by slimming. Saved fits are
  also much smaller. On the coarsened `melip` example, a full fit falls
  from 49 MB to 0.24 MB, and a slimmed fit to 0.03 MB.
- [`gaussian_smoothed_loglinear_conductance()`](https://wpeterman.github.io/terradish/reference/gaussian_smoothed_loglinear_conductance.md)
  factories are bound to the raster and geometry they were built from
  and stop on another graph. They keep a portable copy of the raster, so
  a saved full fit can be profiled in a new session.
- [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md)
  matches a named `theta` start to the model’s parameters by name.
- [`pairwise_endpoint_covariates()`](https://wpeterman.github.io/terradish/reference/pairwise_endpoint_covariates.md),
  [`pairwise_covariates()`](https://wpeterman.github.io/terradish/reference/pairwise_covariates.md),
  [`mlpe_covariates()`](https://wpeterman.github.io/terradish/reference/mlpe_covariates.md),
  and
  [`wishart_covariates()`](https://wpeterman.github.io/terradish/reference/wishart_covariates.md)
  reject nonfinite values, covariates that do not vary among sites or
  site pairs, repeated or empty column names, and the reserved MLPE
  names `alpha`, `beta`, `tau`, and `rho`.
- [`scale_covariates()`](https://wpeterman.github.io/terradish/reference/scale_covariates.md),
  [`scale_to_0_1()`](https://wpeterman.github.io/terradish/reference/scale_to_0_1.md),
  and graph masks keep the category codes and labels of factor layers.
- Landmark warm starts (`approximation = "landmark"`) subset
  environmental covariates together with the sites.
- [`terradish_assess_settings()`](https://wpeterman.github.io/terradish/reference/terradish_assess_settings.md)
  probes report and print both convergence codes, and the coarse-raster
  comparison uses only probes with a finite likelihood and a converged
  final measurement optimization.
- [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html), and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) work on objects with the
  legacy `radish` class.
- `leverage$S` and `leverage$X` carry dimension names, and
  `leverage$status` says why each array is absent.
- [`mlpe()`](https://wpeterman.github.io/terradish/reference/mlpe.md)
  fits no longer fail on R 4.3 with a
  [`crossprod()`](https://rdrr.io/r/base/crossprod.html) error.

## terradish 1.1.1

- [`terradish_folds()`](https://wpeterman.github.io/terradish/reference/terradish_folds.md)
  now defaults to `seed = NULL` and draws folds from the current
  random-number stream. Supply `seed`, or call
  [`set.seed()`](https://rdrr.io/r/base/Random.html) first, for
  reproducible folds. The previous default was `seed = 1`, so calls that
  relied on it now give different folds unless a seed is supplied.
- Functions with a `seed` argument
  ([`terradish_folds()`](https://wpeterman.github.io/terradish/reference/terradish_folds.md),
  [`simulate_covariance_response()`](https://wpeterman.github.io/terradish/reference/simulate_covariance_response.md),
  [`covariance_response_power()`](https://wpeterman.github.io/terradish/reference/covariance_response_power.md),
  the landmark approximation’s `seed`, and the legacy
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) method) set the
  seed when one is supplied and no longer restore the earlier
  random-number state afterward. CRAN policy does not allow package code
  to write to the global environment, which includes `.Random.seed`.
  Results for a given seed are unchanged.
- Package functions and guide code no longer use `<<-`; state that was
  updated from inside a nested function now lives in a local environment
  or a loop variable. Results are unchanged.
- Examples contain no commented-out code.
  [`?plot.terradish`](https://wpeterman.github.io/terradish/reference/plot.terradish.md)
  now points to the runnable `type = "sigma"` example in
  [`?gaussian_smoothed_loglinear_conductance`](https://wpeterman.github.io/terradish/reference/gaussian_smoothed_loglinear_conductance.md).
- The developer benchmark scripts in `inst/benchmarks` are no longer
  installed with the package; they remain in the GitHub repository.
- Fixed an intermittent hang or crash with the direct solver. When a
  trial conductance made the reduced Laplacian not positive definite,
  terradish raised its error from inside CHOLMOD’s factorization, which
  left Matrix’s shared CHOLMOD workspace in an invalid state. A later
  supernodal factorization in the same R session could then loop forever
  or crash R. terradish now lets CHOLMOD finish before raising the same
  error. The hang appeared with the supernodal factorization
  (`solver_control = list(factorization = "supernodal_ll")`), which
  [`terradish_assess_settings()`](https://wpeterman.github.io/terradish/reference/terradish_assess_settings.md)
  can recommend.
- [`conductance_surface()`](https://wpeterman.github.io/terradish/reference/conductance_surface.md)
  now forms the reduced graph Laplacian as a principal submatrix of the
  full Laplacian instead of through a sparse projection. The result is
  identical; graph construction on a raster of one million pixels drops
  from more than 45 minutes to under a minute, and models can be fitted
  on graphs of that size in minutes to tens of minutes on one core.
- Vignettes are now numbered in reading order, from
  `01. Getting Started with terradish` to
  `12. How the Salamander Example Data Were Generated`, in both their
  titles and file names, so that R, RStudio, and CRAN list them in
  order. Vignette names gained a numbered prefix: use, for example,
  [`vignette("v01-getting-started", package = "terradish")`](https://wpeterman.github.io/terradish/articles/v01-getting-started.md).
- Added a package website, <https://wpeterman.github.io/terradish/>,
  with the guides grouped by purpose and the help pages grouped by task.
- The development version is available as prebuilt binaries from
  R-universe, <https://wpeterman.r-universe.dev>. The README gives the
  install command.
- Documentation review. Help pages now describe the code where the two
  disagreed: the `nu` guidance in
  [`terradish_assess_settings()`](https://wpeterman.github.io/terradish/reference/terradish_assess_settings.md),
  the plain-list return of
  [`NewtonRaphsonControl()`](https://wpeterman.github.io/terradish/reference/NewtonRaphsonControl.md)
  and
  [`HagerZhangControl()`](https://wpeterman.github.io/terradish/reference/HagerZhangControl.md),
  the reserved `validate` argument, the effect of `directions = 4` on
  resistance, and the `"wishart"` shortcut in
  [`terradish_cv_folds()`](https://wpeterman.github.io/terradish/reference/terradish_cv_folds.md).
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  elements, cross-validation columns, interval scales, and the model
  interfaces are documented in full, a parameter-name glossary was added
  to
  [`?terradish`](https://wpeterman.github.io/terradish/reference/terradish.md)’s
  package page, help topics were retitled by task and grouped into
  families, and
  [`?radish_compatibility`](https://wpeterman.github.io/terradish/reference/radish_compatibility.md)
  maps the deprecated radish names.
- Examples keep one `melip` site per raster cell and name layers before
  scaling, so they run without warnings.
- Vignettes state what spatial cross-validation scores (pairs within
  each held-out block), read `within_one_se` as a descriptive flag, and
  name the block that drives a difference. The simulation-design and
  large-landscapes guides now show their output, and every guide has an
  open quick reference.
- `DESCRIPTION` names Denis Demidov as copyright holder of the bundled
  AMGCL library.
- [`print()`](https://rdrr.io/r/base/print.html) for cross-validation
  results lists each measurement model once.
- `plot(fit)` with neither `type` nor `data` now draws the fit plot with
  a message. Before, it stopped because the default type needs `data`.
  An explicitly requested type that needs `data` still stops.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) accepts only
  `method = "permutation"`, the one implemented method; `"parametric"`
  always stopped with an error and is no longer offered.
  `terradish(validate = TRUE)` now warns that the argument is deprecated
  and ignored.
- [`NewtonRaphsonControl()`](https://wpeterman.github.io/terradish/reference/NewtonRaphsonControl.md)
  and
  [`HagerZhangControl()`](https://wpeterman.github.io/terradish/reference/HagerZhangControl.md)
  return classed lists, as
  [`ArmijoControl()`](https://wpeterman.github.io/terradish/reference/ArmijoControl.md)
  does. Their elements are unchanged.
- [`generalized_wishart()`](https://wpeterman.github.io/terradish/reference/generalized_wishart.md)
  names its nuisance parameters `tau` and `sigma`, as the other
  measurement models do. Estimates are unchanged, but `fit$fit$phi` and
  `summary()$phi_table` gain row names, the zero-variance rule for
  `sigma` now applies to these fits, and cross-validation checkpoints
  made with this model must be recomputed.
- [`terra_radish_scale_optim()`](https://wpeterman.github.io/terradish/reference/legacy_terra_radish_scale_optim.md)
  signals a deprecation warning, like the other legacy radish wrappers.
- “Removed unused spatial covariates” is raised once per call to
  [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md),
  [`terradish_cv_folds()`](https://wpeterman.github.io/terradish/reference/terradish_cv_folds.md),
  [`covariance_response_power()`](https://wpeterman.github.io/terradish/reference/covariance_response_power.md),
  [`terradish_scale_optim()`](https://wpeterman.github.io/terradish/reference/terradish_scale_optim.md),
  [`gaussian_scale_profile()`](https://wpeterman.github.io/terradish/reference/gaussian_scale_profile.md),
  and
  [`terradish_assess_settings()`](https://wpeterman.github.io/terradish/reference/terradish_assess_settings.md),
  not once per fold or refit.
- [`terradish_cv_folds()`](https://wpeterman.github.io/terradish/reference/terradish_cv_folds.md)
  accepts `model = "wishart_covariance"` and
  `model = "generalized_wishart"`. The short string `"wishart"` is
  unchanged and still selects `generalized_wishart`.
- [`gaussian_scale_summary()`](https://wpeterman.github.io/terradish/reference/gaussian_scale_summary.md)
  warns that `sigma` is in degrees once per session for a
  longitude/latitude raster, not on every call. The `native_unit` column
  still reads `"degrees"` each time.
- The two `melip` rasters now carry distinct layer names, `altitude` and
  `forestcover`. Their values are unchanged.
- New test comparing `curvature = "gauss_newton"` with the exact
  curvature for `mlpe`. Coefficients agree, but standard errors can
  differ materially (by about a factor of two in one configuration), so
  [`?terradish`](https://wpeterman.github.io/terradish/reference/terradish.md)
  and the large-landscapes guide now advise exact standard errors for
  MLPE fits.

## terradish 1.1.0

- New vignette, `vignette("mlpe-pairwise-distance")`: fitting and
  interpreting pairwise genetic distances (FST) with MLPE on the `melip`
  data, including every MLPE nuisance parameter, conditional
  coefficients, likelihood-ratio tests, and spatial cross-validation.
- Shortened the vignettes by removing repeated caveats and restatements
  while keeping every reading, scale, and decision rule.
- Reduced the package size by resizing the help-page logo (1.3 MB to 76
  KB).
- `plot(type = "marginal")` and `plot(type = "marginal_response")` now
  set their default y-axis title with
  [`labs()`](https://ggplot2.tidyverse.org/reference/labs.html), so a
  user’s `labs(y = ...)` is applied instead of being silently overridden
  by the scale name.
- Documented every element returned by
  [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md),
  [`terradish_grid()`](https://wpeterman.github.io/terradish/reference/terradish_grid.md),
  and
  [`terradish_distance()`](https://wpeterman.github.io/terradish/reference/terradish_distance.md),
  and corrected
  [`?mlpe`](https://wpeterman.github.io/terradish/reference/mlpe.md):
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  reports `rho` on the logit scale, and `plogis(rho) / 2` gives the
  shared-site correlation.
- Added the Peterman and Pope (2021) method reference to DESCRIPTION.
- Vignettes now read their key outputs in plain terms: conductance
  ratios with intervals, AIC and cross-validation decision rules, the
  likelihood-ratio test, Gaussian scale summaries, and the full MLPE
  nuisance-parameter summary. A decision rule for choosing a covariance
  (Wishart) or pairwise-distance (MLPE) response, runnable quick
  references, and a complete set of cross-links were added;
  development-history and repeated caveat text was cut.
- Removed internal workflow notes and absolute local paths from the
  installed individual-salamander provenance files, and dropped
  duplicate figure copies.
- Use logarithmic viridis colors for conductance maps throughout the
  vignettes, retaining original-unit labels and shared estimate/interval
  limits.
- Retry a nonconverged nuisance warm start from the model’s default
  values within the caller’s bounds. Failed retries remain failures, and
  diagnostic warnings and convergence tolerances are unchanged.
- Added a shared simulation and data-generation guide, genetic-response
  and method-specific plotting demonstrations, and clearer explanations
  and links across the pond and individual-based vignettes.
- Added a focused individual-genotype SNP resistance vignette with raw
  matched microsatellites, nonlinear drying, spatial prediction, and
  explicit IBE limits.
- Require successful outer and final nuisance convergence for CV,
  likelihood-ratio inference, and covariance-power summaries; flag
  incomplete convergence in AIC tables.
- Standard MLPE nuisance fitting now profiles regression and residual
  variance analytically before a deterministic correlation search and
  scaled Newton refinement. Resistance-unit changes no longer alter the
  fitted objective.
- Nuisance Hessian inversion now accounts for parameter units, and
  positive coefficients are no longer treated as fixed at zero solely
  because their numerical values are small. Newton steps also handle a
  zero Hessian safely.
- Direct graph solves choose a high-conductance numerical reference on
  stiff graphs by default, preserving the same graph likelihood. The
  original last- vertex reference remains available through the direct
  solver control. Direct solves now reject unresolved linear systems
  using a reported residual tolerance; numerically invalid trials cannot
  silently enter the likelihood.
- Ordinary two-component Wishart nuisance fits now use a deterministic
  variance-component profile before Newton refinement. This prevents
  warm starts with negligible log-nugget derivatives from retaining an
  inferior likelihood and making objective and derivative evaluations
  depend on fit history. Fixed predictive parameters and custom bounds
  are preserved.
- Addressed CRAN manual review with method references in DESCRIPTION and
  return-value documentation for exported legacy wrappers and plot
  printing.
- Removed working-directory changes from source-loaded parallel workers
  and kept the spline guide’s plotting examples from changing caller
  graphics settings. Source-loaded least-squares workers now resolve the
  regression fitter explicitly from nlme. MLPE workers explicitly
  resolve Matrix functions, and worker setup includes the
  nuisance-profile helpers used by the combined package.
- Precomputed the displayed results and figures in eight computational
  guides while shipping their executable R Markdown sources. Other
  guides use saved results or lightweight examples. Continuous
  integration rebuilds executable guides and runs the full test suite.
- Load multiScaleR when its optional smoothing backend is used.

## terradish 1.0.0

- First CRAN release candidate of the supported symmetric resistance
  core. Directed, hierarchical, drift, selected-pair, Kron, block-CG,
  and legacy cross-validation prototypes remain on the experimental
  branch.
- Fit log-linear, fixed-degree spline, and Gaussian-scale conductance
  with MLPE or site-contrast Wishart responses. Use exact direct or AMG
  graph solvers.
- Added fixed-domain spatial cross-validation, Gaussian scale profiles,
  covariance and interval methods, convergence records, and effective
  Wishart information sensitivity tools.
- Corrected Gaussian alignment and scale units, covariance centering,
  spline prediction, optimizer stopping, and model-selection sample
  sizes. BIC and [`nobs()`](https://rdrr.io/r/stats/nobs.html) use the
  number of focal sites rather than site pairs.
- Rebuilt the core documentation around model interpretation, response
  assumptions, predictive comparison, and limits on causal inference.
- Reworded the package DESCRIPTION after CRAN incoming checks flagged
  two spelling false positives. Package behavior is unchanged.
- Reduced CRAN check time with smaller, explicitly labeled vignette
  examples and a short routine test set. Longer multi-fit integration,
  simulation, solver, and plotting regressions remain in the full suite
  run by continuous integration on Windows, macOS, and Linux.
- Precomputed the displayed results and figures in five computational
  guides while shipping their full executable R Markdown sources. The
  remaining guides continue to run during routine package checks.

## terradish 0.0.62

- `aic_table(BIC = TRUE)` now uses the number of focal sites
  (individuals or populations) as the BIC sample size, matching AICc. It
  previously used the number of site pairs, which are not independent
  observations. BIC values and, potentially, BIC rankings change.
- [`nobs()`](https://rdrr.io/r/stats/nobs.html) now returns the number
  of focal sites instead of the number of site pairs, so
  [`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) agrees with
  `aic_table(BIC = TRUE)`.
- Updated the inference help, the model-comparison guide, and tests to
  the new convention.

terradish 0.0.61

| \* Clarified that Gaussian raster pre-scaling is unnecessary with internal standardization, but does not change its smoothed standardized values. \* Corrected the matched Wishart covariance and squared-distance help to state that their implemented contrast objectives agree numerically. \* Added a regression test for Gaussian pre-scaling equivalence. |
|----|
| \* Bound Gaussian factory settings when the factory is created. Factories built in a loop now retain their own raster choices, smoothing bounds, standardization setting, and scale conversion factor. |
| terradish 0.0.59 |

- Fixed
  [`covariance_response_power()`](https://wpeterman.github.io/terradish/reference/covariance_response_power.md)
  so Gaussian-scale truths generate responses at the reported map-unit
  smoothing width. Previously the width was divided by cell width twice,
  invalidating Gaussian power and recovery results when cells were not
  one map unit wide.

## terradish 0.0.58

- Repaired corrupted mathematical symbols in the model-comparison and
  spline guides, and standardized coefficient and subscript notation
  across the docs.
- Corrected the MLPE covariate equation’s row-vector product, typeset
  Gaussian kernel distances, and clarified the likelihood-ratio
  reference conditions.
- Rebuilt all eight vignettes and checked rendered equations and
  function help.

## terradish 0.0.57

- Added fast analytic-derivative and AMG agreement tests that run on
  CRAN.
- Recorded final core regression audits and release validation evidence.
- Corrected the spline fit-plot caption to describe its resistance axis
  and descriptive regression line.
- Included computed spline and model-comparison guide outputs in
  ordinary source builds by removing their old environment-dependent
  evaluation switch.

## terradish 0.0.56

- Rebuilt the eight core guides and README around conditional
  interpretation, effective Wishart information, predictive comparison,
  and common pairwise inputs.
- Replaced unavailable precomputed power sections with explicit
  reproducible study-design recipes, and removed unverified timing
  claims.
- Updated package and citation metadata for the supported core scope.

## terradish 0.0.55

- Rewrote Wishart information guidance and documented covariance
  construction, conditional environmental effects, and inference across
  plausible nu values.
- Explained convergence, smoothing-scale bounds, spline shape
  diagnostics, retained prediction transformations, and model-comparison
  limits.
- Added runnable inference, profile, and predictive cross-validation
  examples, and updated the package overview and spelling dictionary.

## terradish 0.0.54

- Changed the default graph neighborhood to eight directions and
  improved duplicate-site, disconnected-component, cropping, and
  parallel-worker notices.
- Selected AMG above the large-graph threshold regardless of the number
  of right-hand sides.
- Added stored raster scaling and new-landscape prediction using fitted
  log-linear terms, spline bases, and Gaussian standardization.
- Added combined pairwise covariates, spline monotonicity summaries, and
  separate simulation and fitting information through nu_fit.
- Warned about within-diagonal covariance responses and rejected missing
  or invalid Wishart information. Excluded nonconverged fits from power
  summaries.

## terradish 0.0.53

- Added per-formula conductance factories, repeated folds, paired
  comparisons, and input signatures that prevent incompatible checkpoint
  resumption.
- Added fixed-nuisance predictive scoring for measurement-model
  comparisons within a likelihood family, including valid no-structure
  boundary fits.
- Reported failed folds explicitly, kept incomplete totals unavailable,
  and ranked models on common successful folds. Recorded baseline
  failures separately from valid model scores.
- Corrected the uniform baseline for Gaussian and spline comparisons.

## terradish 0.0.52

- Added covariance, confidence interval, observation-count, Wishart nu
  sensitivity, Gaussian scale profile, and IBE ratio methods.
- Recorded convergence and boundary diagnostics, tightened optimizer
  stopping, checked likelihood-ratio nesting, and reported environmental
  boundary tests.
- Corrected active-bound Newton steps and MLPE nuisance warm starts.
  Stabilized MLPE correlation calculations near their bounds without
  relaxing tolerances.
- Preserved identified conductance parameters at zero environmental
  effects, and included conductance uncertainty in joint nuisance-ratio
  uncertainty.

## terradish 0.0.51

- Corrected even-grid Gaussian alignment, limited default scale bounds
  to three-sigma kernel support, and warned about larger truncated
  kernels.
- Fitted covariance Wishart models on site contrasts and centered their
  covariance residuals, matching the covariance-derived distance
  likelihood.
- Reused fitted spline knots and centering in prediction, plotting, and
  exact refinement. Centered each spline basis over its active fitting
  graph.
- Unified joint, outer-search, and simulation Gaussian scales in map
  units. Outer search now defaults to the terradish kernel and counts
  estimated scales in degrees of freedom and AIC.
- Scaled raster layers independently in scale_to_0_1(), preserving
  missing values and mapping constant layers to zero.
- Rebuilt Wishart environmental kernels from the same pairwise
  differences used by MLPE, without implicit variance normalization.
  Added transform choices, PSD checks, and consistent site-subset
  reconstruction.
- Required landgraph 0.0.3, with truthful covariance metadata and the
  owner-approved gower default for grouped genetic covariance.

## terradish 0.0.50

- Restricted the core package to supported undirected models,
  direct/auto/AMG solvers, and approximations followed by exact
  refinement. Experimental models, solvers, legacy cross-validation, and
  result helpers remain preserved on the experimental branch.
- Updated exports, examples, and tests to enforce the core scope.

## terradish 0.0.49

- Relocated shared comparison, cross-validation, and matrix helpers
  without changing their behavior, preparing the core package split.

## terradish 0.0.48

- Recorded the core-release plan, reproducible numerical baselines, and
  original package validation. Preserved the existing vignette paragraph
  formatting.

## terradish 0.0.47

- Added fixed-domain cross-validation with reproducible spatial or
  balanced random folds, per-fold nuisance profiling,
  uniform-conductance baseline scores, checkpoint files, and optional
  slim fit retention. The documentation states the likelihood-family
  boundary for interpreting held-out scores.
- Added
  [`slim_terradish()`](https://wpeterman.github.io/terradish/reference/slim_terradish.md)
  and `terradish(..., slim = TRUE)` for removing model closures and
  other optional large components before serialization while retaining
  coefficient and likelihood summaries.
- Reused one PSOCK worker pool across derivative evaluations within a
  Windows fit instead of starting a new cluster at every evaluation.
- Added `measurement_control` for the inner nuisance profile and
  recorded its final convergence code and iteration count, with guidance
  for smooth generalized-Wishart models.

## terradish 0.0.46

- Reconciled the package overview, function help, examples, vignettes,
  and benchmark guidance with the shared process-model and
  measurement-model hierarchy. Documentation now distinguishes
  conditional conductance associations from causal movement or
  demographic interpretations, states the admissibility requirements for
  generalized-Wishart distances, separates the roles of Wishart `tau`,
  `sigma`, and `nu`, and treats Gaussian `sigma` as a raster-smoothing
  parameter rather than a movement scale.

- Added comparison-contract checks to
  [`aic_table()`](https://wpeterman.github.io/terradish/reference/aic_table.md)
  and [`anova()`](https://rdrr.io/r/stats/anova.html) so models with
  different responses, likelihood families, pair subsets, or Wishart
  degrees of freedom are rejected.
  [`AIC.terradish()`](https://wpeterman.github.io/terradish/reference/terradish_methods.md)
  now honors its `k` argument, and information-criterion tables retain
  the correct log likelihood when model labels are duplicated.

- [`simulate_covariance_response()`](https://wpeterman.github.io/terradish/reference/simulate_covariance_response.md)
  now rejects Wishart degrees of freedom below the covariance dimension
  and preserves valid noninteger values instead of silently truncating
  them.

- Replaced examples that applied `generalized_wishart` directly to an
  unchecked FST matrix with admissible simulated distance responses or
  Gaussian-distance likelihoods.

- Added
  [`check_distance_response()`](https://wpeterman.github.io/terradish/reference/check_distance_response.md)
  and automatic fit-time validation for generalized-Wishart responses.
  The diagnostic tests the positive semidefiniteness of the centered
  Gram matrix, reports the magnitude of any violation, and rejects
  inadmissible or malformed matrices without silently applying a
  Euclidean correction.

- Trimmed the vendored `amgcl` header library from 137 files (1.56 MB)
  to the 25 headers `src/` actually compiles against (312 KB), removing
  the MPI, CUDA, VexCL, Eigen, and Epetra backends the package never
  builds. The kept set is the transitive `#include` closure of the seven
  headers included from `src/*.cpp`; the package compiles and the AMG
  solver tests pass unchanged. This also relieves a Windows `MAX_PATH`
  hazard, since the deleted `inst/include/amgcl/mpi/...` paths were the
  deepest in the tarball.

- `configure` and `cleanup` are now tracked with the execute bit set, so
  a Unix build straight from a git clone works without `R CMD build`
  having to correct the mode.

- Replaced the remaining `1:length()`, `1:nrow()`, and `1:maxit` loop
  bounds with [`seq_along()`](https://rdrr.io/r/base/seq.html),
  [`seq_len()`](https://rdrr.io/r/base/seq.html), and
  [`sample.int()`](https://rdrr.io/r/base/sample.html). The optimizers
  now validate `maxit` up front instead of relying on `1:maxit` to
  produce a sensible sequence, so `maxit = 0` errors clearly rather than
  silently iterating twice.

- Documented the last two undocumented S3 methods,
  `print.terradish_covariance_power` and
  `print.terradish_setting_assessment`, each with a “how to read the
  output” walkthrough, `\seealso`, and a runnable example. All 47
  registered S3 methods now have a help page. Added examples and
  `\seealso` to
  [`?terradish_methods`](https://wpeterman.github.io/terradish/reference/terradish_methods.md)
  and `?terradish_cv_replicates_methods`, which previously had neither;
  the latter also gained guidance on reading the mean and standard
  deviation of the held-out log-likelihood.

- [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md)
  gains a `verbose` argument and **fitting is now quiet by default**.
  Previously the default `control` carried `verbose = TRUE`, so every
  fit printed a Newton-Raphson iteration trace, and it did so with
  [`cat()`](https://rdrr.io/r/base/cat.html), which
  [`suppressMessages()`](https://rdrr.io/r/base/message.html) cannot
  silence. All 27 optimizer and line-search traces now go through
  [`message()`](https://rdrr.io/r/base/message.html). `verbose = TRUE`
  restores the per-iteration report; passing it explicitly overrides
  `control$verbose`, while leaving it alone lets a hand-built `control`
  object speak for itself. The noisier line-search trace stays a
  separate opt-in through
  `NewtonRaphsonControl(ls.control = HagerZhangControl(verbose = TRUE))`.
  `terradish_hierarchical()`,
  [`terradish_assess_settings()`](https://wpeterman.github.io/terradish/reference/terradish_assess_settings.md),
  and
  [`terradish_scale_optim()`](https://wpeterman.github.io/terradish/reference/terradish_scale_optim.md)
  also default to `verbose = FALSE` now.

- `terradish_hierarchical()` no longer aborts when one `tau2_grid` value
  fails. A large tau2 weakens the field penalty and can leave the
  nuisance subproblem numerically singular, so following the package’s
  own “consider widening `tau2_grid`” warning could kill the fit
  outright. Failing grid points are now skipped with a warning naming
  them, recorded as `NA` in the `tau2_selection` table, and excluded
  from the selection; the grid-edge warning now describes the edge of
  the *usable* range. A fixed `tau2` that fails reports what happened
  and what to try instead, rather than surfacing a raw LAPACK error.

- Every `\dontrun{}` example is gone. The eleven that remained
  referenced objects that were never defined, or were self-contained but
  slow, so none of them could be copied and run. They are now complete,
  runnable `\donttest{}` examples on the bundled `melip` data or a small
  synthetic lattice, each verified to run in a few seconds (the whole
  set takes about 65 seconds).
  [`terradish_scale_optim()`](https://wpeterman.github.io/terradish/reference/terradish_scale_optim.md)
  also gained a much fuller `@return`, and its `lower`/`upper`
  documentation now states that the default `scale_fun` measures sigma
  in raster **cells**, not map units; the old example’s bounds were far
  outside a useful range.

- Fixed the profile-likelihood Hessian when a nuisance parameter is
  estimated on an active box constraint. `radish_subproblem()` applied
  the implicit-function correction `dphi/dE` to every nuisance
  parameter, including ones pinned at a bound, which cannot move. The
  correction is now restricted to the free parameters. This affected
  [`wishart_covariates()`](https://wpeterman.github.io/terradish/reference/wishart_covariates.md)
  whenever a kernel coefficient was estimated at exactly 0: the reported
  Hessian, and therefore every standard error, confidence interval, and
  Wald p-value derived from it, was biased by roughly 1.6% in the
  bundled example. Estimates, log-likelihoods, and gradients were
  unaffected.

- Added `tests/testthat/test-analytic-derivatives.R`, which validates
  the analytic gradient and Hessian of
  [`terradish_algorithm()`](https://wpeterman.github.io/terradish/reference/terradish_algorithm.md)
  against `numDeriv` for every measurement and conductance model the
  package ships, and regression tests the constrained-nuisance case
  above.

- Documented the S3 methods for `terradish_directed` and
  `terradish_hierarchical` objects, which previously had no help pages:
  `?terradish_directed_methods` and `?terradish_hierarchical_methods`
  now explain what
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html), and
  [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  return and how to read them.

- Added the missing `@return` sections to
  [`NewtonRaphsonControl()`](https://wpeterman.github.io/terradish/reference/NewtonRaphsonControl.md)
  and
  [`HagerZhangControl()`](https://wpeterman.github.io/terradish/reference/HagerZhangControl.md).

- Expanded the `melip` dataset documentation with grid dimensions, value
  ranges, units, coordinate system, and a runnable example, and
  corrected the getting-started vignette, which described the data as 34
  sites (it is 37) and altitude as meters (the layer is pre-rescaled to
  roughly the unit interval).

- Expanded the package-level help
  ([`?terradish`](https://wpeterman.github.io/terradish/reference/terradish.md))
  into a real entry point: main functions grouped by role, plus pointers
  to every vignette.

- Made the vignette closings consistent: all ten now end with a
  quick-reference workflow block, a summary-of-key-functions table, and
  a see-also list, and `large-landscapes` now uses the same heading
  levels as the rest.

- Moved the unused generalized-Wishart benchmark harness out of `R/` to
  `inst/benchmarks/generalized-wishart-timing.R`. It was dead code that
  called [`set.seed()`](https://rdrr.io/r/base/Random.html) without
  restoring the RNG and depended on the archived `RandomFields` package.
  Dropped the now-unused `nloptr` and `corMLPE` from `Suggests`;
  `terradish` implements MLPE itself and never called `corMLPE`.

- `inst/CITATION` now derives its version and year from the DESCRIPTION
  instead of hard-coding them, and `Authors@R` records both authors’
  ORCIDs.

## terradish 0.0.44

- Prepared the package for CRAN submission: corrected the `LICENSE` file
  to the standard two-field form, xz-compressed the bundled `melip`
  data, declared the `grDevices`,
  [`methods::as`](https://rdrr.io/r/methods/as.html), and
  [`stats::formula`](https://rdrr.io/r/stats/formula.html)/[`stats::optim`](https://rdrr.io/r/stats/optim.html)
  imports, and extended `.Rbuildignore` to exclude development
  artifacts.
- Guarded [`set.seed()`](https://rdrr.io/r/base/Random.html) in
  `terradish_cv()`,
  [`simulate_covariance_response()`](https://wpeterman.github.io/terradish/reference/simulate_covariance_response.md),
  and
  [`simulate.radish()`](https://wpeterman.github.io/terradish/reference/legacy_radish_methods.md)
  so they no longer change the user’s global random state; the RNG is
  saved and restored on exit.
- `terradish_hierarchical()` now detects when the measurement model
  profiles to `tau = 0` (no detectable resistance-distance signal). The
  conductance surface is unidentified there, so the fit is returned with
  a warning and `NA` standard errors, effective degrees of freedom, and
  AIC instead of inverting a singular Hessian. It also warns when the
  selected `tau2` sits at the edge of `tau2_grid`.
- `terradish_directed()` now fails fast with a clear message when a
  Wishart measurement model is supplied without `nu`.
- Fixed the Laplace marginal log-likelihood in
  `terradish_hierarchical()` to use the joint penalized curvature of the
  covariate and field coefficients. The previous field-block-only
  determinant could overstate support for large `tau2` values when the
  field started absorbing covariate signal.
- Fixed an infinite loop in the Hager-Zhang line search (`bisect()` in
  `hager_zhang.R`), used by `BoxConstrainedNewton()` for every
  measurement model’s nuisance-parameter fit. The bisection terminated
  on an absolute interval-width threshold (`.Machine$double.eps`), but
  the smallest representable gap between two doubles of magnitude
  `|alpha|` is `~|alpha| * eps`; once the bracketing step lengths grew
  past 1, the midpoint `(a + b) / 2` could no longer fall strictly
  between `a` and `b`, the interval stalled above the absolute
  threshold, and the loop spun forever. A flat, numerically noisy
  nuisance objective (seen with `generalized_wishart` on some fits)
  pushes the line search into exactly that regime. Now uses a
  scale-relative threshold (`eps * max(1, |a|, |b|)`) plus a
  midpoint-stagnation guard; small-step behavior is unchanged.

## terradish 0.0.43 (dev)

- Fixed `terradish_directed_algorithm()` to normalize the directed
  commute-time covariance `E` before the measurement-model subproblem
  (dividing `dL/dE` back by the same factor). On large graphs `E` grows
  with the graph (commute time is roughly `2 * |edges| *` resistance),
  which ill-conditioned the nuisance-parameter Hessian and made
  `BoxConstrainedNewton()`’s diagonal-eigenvalue inverse fail with
  “system is computationally singular”; the optimizer’s `tryCatch`
  swallowed the error and the objective collapsed to the `1e12`
  sentinel, so directed fits silently failed to move off the start point
  on fine rasters. Because the measurement-model likelihood enters `E`
  linearly, the rescaling is exactly likelihood-invariant: the
  log-likelihood, the directional `gamma`, and the gradient are
  unchanged (verified identical across normalization scales to ~1e-18).
  Directed fits now run out-of-the-box at landscape scale with the
  reference `"matrix"` solver.

## terradish 0.0.42 (dev)

- Added `solver = "sparse_lu_cpp"` for `terradish_directed()` and
  `terradish_directed_algorithm()`, using an Eigen SparseLU C++ backend
  that caches one factorization per focal absorber and reuses it for the
  forward hitting-time solve and transpose adjoint solve.
- Added regression coverage comparing directed SparseLU covariance and
  gradient output against the reference Matrix backend, and updated the
  directional vignette performance guidance.
- Added the lowercase `logml` return field to `terradish_hierarchical()`
  as an alias for the existing `logML` marginal-likelihood value,
  including fixed numeric `tau2` fits, and clarified that `loglik`
  excludes the field penalty.

## terradish 0.0.41 (dev)

- Added `directed_rates()` and new `plot.terradish_directed()`
  directional visualizations for edge-rate bias and combined
  symmetric-conductance plus directional-bias maps.
- Expanded the directional-conductance vignette with a cached fitted
  example, likelihood-ratio comparison against the reversible special
  case, edge-rate summaries, and interpretation guidance for directional
  plots.
- Added a focused large-landscape curvature benchmark script and
  corresponding vignette guidance comparing exact and Gauss-Newton
  curvature.

## terradish 0.0.40 (dev)

- Added a `curvature` argument to
  [`terradish()`](https://wpeterman.github.io/terradish/reference/terradish.md)
  and
  [`terradish_algorithm()`](https://wpeterman.github.io/terradish/reference/terradish_algorithm.md)
  (`"exact"` default, or `"gauss_newton"`). The Gauss-Newton/Fisher
  curvature drops the two residual-weighted second-derivative terms, is
  positive semidefinite, needs only first derivatives of conductance,
  and equals the exact Hessian at a well-fitting optimum. It flows
  unchanged into
  [`vcov()`](https://rdrr.io/r/stats/vcov.html)/[`summary()`](https://rspatial.github.io/terra/reference/summary.html)/[`confint()`](https://rdrr.io/r/stats/confint.html),
  so the Fisher information becomes the parameter covariance and the
  standard errors are information based.
- Added `solver = "block_cg"`, a Jacobi-preconditioned block conjugate
  gradient (O’Leary) sharing one Krylov space across all focal
  right-hand sides, for small or well-conditioned graphs.
- Added `terradish_kron_reduce_tiled()`, an exact out-of-core Schur/Kron
  reduction onto the focal sites that matches `terradish_kron_reduce()`
  exactly while keeping peak memory in check. By default
  (`method = "auto"`) it uses the fast single-shot reduction while its
  estimated factorization fits `mem_budget` (default 4 GB), and falls
  back to recursive nested dissection only when it would not – so the
  common case stays fast and the bounded path is reserved for the regime
  where the single-shot factor (and a one-level tiling, whose separator
  factorization grows ~N^1.6) would run out of memory. Nested dissection
  bisects the interior by a thin separator into two independent halves,
  reduces each recursively, and eliminates the separator last (a
  multifrontal extend-add), bounding every single factorization by a
  separator width; `n_tiles` is its leaf size. With `cores > 1` the
  independent recursive halves are reduced in parallel by forking on
  Unix (the budget halves down the recursion); the chosen `method` and
  the factor estimate are returned. Supplying an explicit `tiles`
  partition instead uses a flat two-level substructuring that
  parallelizes across tiles (fork on Unix, socket cluster on Windows).
  Every path is identical to the sequential single-shot result, and
  focal vertices are never eliminated, so focal effective resistances
  are preserved exactly.
- Extracted the shared landscape-genetic primitives to the new
  `landgraph` package and now import them from there: the genetic
  covariance/distance helpers
  ([`cov_from_biallelic()`](https://rdrr.io/pkg/landgraph/man/cov_from_biallelic.html),
  [`cov_from_genetic_data()`](https://rdrr.io/pkg/landgraph/man/cov_from_genetic_data.html),
  [`fst_from_biallelic()`](https://rdrr.io/pkg/landgraph/man/fst_from_biallelic.html),
  [`dist_from_cov()`](https://rdrr.io/pkg/landgraph/man/dist_from_cov.html),
  [`dist_from_biallelic()`](https://rdrr.io/pkg/landgraph/man/dist_from_biallelic.html))
  and the directional edge-covariate builders (`edge_gradient()`,
  `edge_flow()`). These are re-exported from terradish, so existing code
  and documentation links are unchanged.
- Moved the DRAGON structured-coalescent directed engine to its own
  package, `dragonflow` (asymmetric gene flow as a function of
  directional covariates). It is no longer shipped in terradish; install
  `dragonflow` to use `dragon()` and `dragon_collinearity()`. terradish
  remains focused on symmetric resistance.

## terradish 0.0.39

- Clarified Wishart `nu` guidance for microsatellite workflows,
  AIC/AICc/BIC model-comparison guidance, and CRAN installation text for
  `corMLPE`
- Added focused regression coverage for non-symbol formula responses and
  named Hessian output

## terradish 0.0.38

- Fixed covariance-response power summaries so no-signal boundary fits
  count as parameter non-detections, and revised the simulation-design
  vignette to demonstrate how marker count, site count, and the
  `tau / sigma` signal ratio affect power

## terradish 0.0.37

- Refined settings assessment guidance and related optimizer
  documentation, expanded simulation-design vignette support files, and
  updated vignette cross-links while excluding `vignettes/precompute.R`
  from package builds

## terradish 0.0.36

- Removed unsupported and unverifiable formal references from package
  documentation and vignettes
- Corrected the McCullagh generalized Wishart citation and added formal
  references for already-cited MLPE and genomic relationship methods

## terradish 0.0.35

- Clarified that Wishart `nu` is an effective degrees-of-freedom value,
  with SNP and microsatellite guidance across help pages, README, and
  vignettes
- Expanded vignette cross-links for Wishart covariance, spline
  conductance, and Gaussian scale-of-effect workflows

## terradish 0.0.34

- Fixed
  [`covariance_response_power()`](https://wpeterman.github.io/terradish/reference/covariance_response_power.md)
  so that scenarios in which every replicate failed to converge produce
  result rows with `NA` conductance correlations instead of aborting the
  entire cell with “no complete element pairs”; downstream summaries and
  parameter recovery tables now reflect the failed fits transparently

## terradish 0.0.33

- Restored base R visibility behavior for
  [`plot.terradish()`](https://wpeterman.github.io/terradish/reference/plot.terradish.md),
  so top-level plotting calls auto-render while assigned calls remain
  quiet until explicit [`print()`](https://rdrr.io/r/base/print.html)
- Simplified plotting examples in the README and getting-started
  vignette to match the visible-return plotting contract
- Added focused regression coverage for plotting visibility and explicit
  print behavior across returned plot objects
- Added
  [`covariance_response_power()`](https://wpeterman.github.io/terradish/reference/covariance_response_power.md)
  for Wishart covariance-response power screening across focal sample
  sizes and sampling strategies

## terradish 0.0.31

- Expanded vignette guidance for Wishart kernel covariates in joint IBR
  and IBE workflows
- Stabilized generalized Wishart kernel-covariate fits by symmetrizing
  the projected inverse before eigendecomposition
- Added a regression test for finite, real-valued generalized Wishart
  kernel-covariate fits

## terradish 0.0.30

- Added
  [`wishart_covariates()`](https://wpeterman.github.io/terradish/reference/wishart_covariates.md)
  for Wishart measurement models with nonnegative site-level
  covariance-kernel weights
- Supported both `wishart_covariance` and `generalized_wishart`
  likelihoods through the new kernel-covariate measurement-model factory
- Added focused tests for kernel construction, base Wishart equivalence,
  generalized Wishart support, subsetting, and optimizer integration

## terradish 0.0.29

- Added the package sticker to the main terradish help pages
- Moved legacy `radish*` wrapper documentation to internal help topics
  while preserving compatibility methods and aliases
- Added a regression test confirming
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  still prints compact terradish summaries when legacy `radish` classes
  are absent

## terradish 0.0.28

- Updated vignettes so plots are explicitly printed under the silent
  plotting default
- Fixed the IBE/IBR vignette to use a stable pairwise altitude covariate
  name
- Render-checked all package vignettes to confirm plotting output
  appears as expected

## terradish 0.0.27

- Added package-native focal-support clamping controls for plotting and
  conductance prediction via `support`, `support_probs`, and
  `clamp_covariates`
- Extended support-constrained marginal plotting to Gaussian scale-aware
  conductance workflows
- Updated plotting defaults to return per-panel outputs as individual
  plots (single `ggplot` or named list) and keep plotting calls silent
  unless explicitly printed
- Expanded regression tests for support clamping in standard and
  Gaussian marginal workflows and support-constrained conductance
  prediction
- Updated README and core vignettes with documented support-clamping
  usage patterns for stable tail interpretation

## terradish 0.0.26

- Added conditional confidence intervals for nuisance parameters in
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
- Added
  [`mlpe_response_change()`](https://wpeterman.github.io/terradish/reference/mlpe_response_change.md)
  to summarize MLPE pairwise-covariate effects on the genetic-distance
  response scale
- Documented and demonstrated response-scale MLPE covariate
  interpretation in the IBE/IBR workflow

## terradish 0.0.25

- Added covariance-response marginal plots for `wishart_covariance`
  fits, including support for `smooth_loglinear_conductance`
- Updated plot defaults with cleaner axis styling, compact numeric
  labels, and cowplot-inspired panel presentation without adding a
  cowplot dependency
- Added `marginal_covariates` to subset marginal and marginal-response
  plot panels
- Updated cross-validation helpers to accept supported conductance model
  factories instead of hardcoding `loglinear_conductance`
- Rebuilt fixed-graph conductance factories on train, test, and full
  cross-validation surfaces when supported
- Expanded focused tests for plotting, Wishart covariance responses,
  smooth conductance, Gaussian scale conductance, and cross-validation
  helpers

## terradish 0.0.24

- Added spline-based log-linear conductance workflow with
  `smooth_loglinear_conductance`
- Added a tutorial vignette for spline conductance models
- Added plotting metadata so spline marginal effects are shown against
  original covariate names

## terradish 0.0.23

- Improved optimizer resilience by switching failed Hager-Zhang line
  searches to bounded backtracking
- Added diagnostics for line-search fallback behavior

## terradish 0.0.22

- Added modal imputation for missing allele calls in genetic covariance
  utilities
- Preserved imputation details as attributes for downstream inspection

## terradish 0.0.21

- Stopped tracking local future-development notes in package history
- Kept local planning notes separate from package source files

## terradish 0.0.20

- Generalized genetic covariance utilities for individual- and
  population-level workflows
- Added helpers for converting covariance matrices to pairwise distances
- Improved documentation for covariance-response modeling workflows

## terradish 0.0.19

- Added selected-pair measurement models for fitting subsets of pairwise
  responses
- Added support infrastructure for endpoint covariates in pairwise
  measurement models

## terradish 0.0.18

- Hardened Windows installation workflows
- Refreshed README guidance for package setup and usage

## terradish 0.0.17

- Added optimization setting assessment tools
- Added summaries for solver and approximation choices

## terradish 0.0.16

- Added cached CHOLMOD direct backend support
- Improved reuse of sparse direct solver setup across repeated
  evaluations

## terradish 0.0.15

- Added large-raster efficiency workflows
- Added approximation support for larger landscape genetic surfaces

## terradish 0.0.14

- Improved CRAN namespace compliance
- Cleaned package exports and documentation metadata

## terradish 0.0.13

- Added Gaussian scale plotting support
- Refreshed package documentation for Gaussian scale-aware conductance
  workflows
