## Resubmission

This is a resubmission of the new package terradish, now version 1.1.1
(2026-11-16), previously submitted as 1.1.0. In response to the review of
November 14, 2026, I have:

- Removed commented-out code from the examples. The one commented-out call,
  in `?plot.terradish`, is replaced by a pointer to the runnable
  `type = "sigma"` example in `?gaussian_smoothed_loglinear_conductance`.
- Stopped writing to the global environment. Functions with a `seed`
  argument call `set.seed(seed)` only when the user supplies a seed, and no
  longer save or restore `.Random.seed`. `terradish_folds()` now defaults to
  `seed = NULL`. The developer scripts in `inst/benchmarks`, which wrote to
  `.GlobalEnv`, are no longer included in the package.
- Removed every `<<-` from package functions and vignette code. State updated
  from nested functions now lives in a local environment or a loop variable.
  A new test fails if any package function contains `<<-` or `.GlobalEnv`.

## Other changes since 1.1.0

- Graph construction forms the reduced Laplacian by principal-submatrix
  indexing instead of sparse projection. Results are identical, and a
  one-million-cell graph now builds in seconds rather than tens of minutes.
- The direct solver lets CHOLMOD finish before raising a
  non-positive-definite error, which removes an intermittent hang.
- Vignettes are numbered in reading order.

## R CMD check results

0 errors | 0 warnings | 1 note

- This is a new submission.
- If the incoming check lists Hooten, Peterman, Raybould, or Rothery as
  possibly misspelled, these are author surnames in the method references
  added to DESCRIPTION at CRAN's request.

## Test environments

- win-builder, R-devel (2026-11-14 r90890 ucrt): 1 NOTE, "New submission"
  and the four author surnames described above.
- GitHub Actions, R CMD check with the extended tests: macOS (R release),
  Windows (R release and R-devel), and Ubuntu (R-devel, release, and
  oldrel-1): OK. The Ubuntu R-release job also re-renders every executable
  vignette source.
- Windows 11 x86_64, R 4.6.1: `R CMD check --as-cran --no-manual` on the
  built archive: 0 errors, 0 warnings, and the "New submission" NOTE. A
  local-only NOTE reported that README.md and NEWS.md could not be checked
  because pandoc was not on the check's PATH. The extended test suite passed
  1,959 expectations with no failures.

## Reverse dependencies

This is a new submission, so there are no reverse dependencies.
