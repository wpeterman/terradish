## Submission

This is terradish 2.0.0 (2026-12-03), a new package. My previous
submission, version 1.1.1 (November 16, 2026), is still under review in the
newbies queue. Since then I have made improvements that need to be part of
the package's first CRAN release, so this submission replaces 1.1.1. Please
review version 2.0.0 in its place. Version 1.1.1 can be discarded.

Version 2.0.0 keeps every change that 1.1.1 made in response to the review
of 1.1.0 on November 14, 2026:

- Removed commented-out code from the examples. The one commented-out call,
  in `?plot.terradish`, is replaced by a pointer to the runnable
  `type = "sigma"` example in `?gaussian_smoothed_loglinear_conductance`.
- Stopped writing to the global environment. Functions with a `seed`
  argument, including the new `spline_peak_summary()` and the `summary()`
  method for fitted models, call `set.seed(seed)` only when the user
  supplies a seed, and none saves or restores `.Random.seed`.
  `terradish_folds()` defaults to `seed = NULL`. The developer scripts in
  `inst/benchmarks`, which wrote to `.GlobalEnv`, are not included in the
  package.
- Removed every `<<-` from package functions and vignette code. State updated
  from nested functions lives in a local environment or a loop variable. A
  test fails if any package function contains `<<-` or `.GlobalEnv`, or
  refers to `.Random.seed`.

## Changes since 1.1.1

The major version number marks changes to return values. NEWS.md describes
each change; in brief:

- New `spline_peak_summary()` reports whether a fitted spline response has a
  single interior peak and how often draws from the coefficient covariance
  share it, and `summary()` reports the same table. `terradish()` gains
  `starts` and records the starting points behind every fit
  (`terradish_starts()`, `terradish_start_sets()`).
- Some return values change. `fitted()` gives a zero diagonal for
  `leastsquares()` and `mlpe()` fits. `AIC()` and `BIC()` given several fits
  return a data frame. `terradish_grid()` and `terradish_distance()` read
  Gaussian scales in map units. Fit and marginal-response plots of
  covariance responses use centered values. `s(x, 3)` now means
  `s(x, df = 3)`.
- Stricter input checks on site labels, coordinate reference systems, and
  covariates stop with a message that names the problem.
- `simulate(method = "parametric")` is implemented.

## R CMD check results

0 errors | 0 warnings | 1 note

- This is a new submission.
- If the incoming check lists Hooten, Peterman, Raybould, or Rothery as
  possibly misspelled, these are author surnames in the method references
  added to DESCRIPTION at CRAN's request.

## Test environments

- win-builder, R-devel (2026-11-17 r90926 ucrt): 1 NOTE, "New submission"
  and the four author surnames described above.
- macOS builder, macOS 26.6 arm64 (Apple M1), R 4.6.1 Patched
  (2026-07-27 r90311): Status OK, with no notes.
- Windows 11 x86_64, R 4.6.2: `R CMD check --as-cran` on the built archive,
  examples run with and without `--run-donttest`: 0 errors, 0 warnings, and
  the "New submission" NOTE. A local-only NOTE reported that README.md and
  NEWS.md could not be checked because pandoc was not on the check's PATH.
- Windows 11 x86_64, R 4.6.0: the extended test suite passed 2,223
  expectations with no failures.

## Reverse dependencies

This is a new submission, so there are no reverse dependencies.
