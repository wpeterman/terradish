# 10. Simulating Covariance Data to Plan a Study

The displayed results and figures in this guide were computed from the
executable R Markdown source shipped with the package. Routine package
checks use these precomputed results to keep the CRAN check time modest.
To rerun every code chunk, copy
`system.file("vignette-source", "v10-simulation-design.Rmd", package = "terradish")`
to a writable directory and render that copy with
[`rmarkdown::render()`](https://pkgs.rstudio.com/rmarkdown/reference/render.html).

------------------------------------------------------------------------

**Goal.** Simulate a response under stated assumptions, compare sampling
designs with a small power sweep, and read the resulting tables.

The [data-generation
guide](https://wpeterman.github.io/terradish/dev/articles/v12-data-generation.md)
explains the landscapes, SLiM histories, sampling, and matched markers
used in these examples. Open it in R with
[`vignette("v12-data-generation", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v12-data-generation.md).

## How many ponds would you sample?

Suppose field effort allows visits to 12, 18, or all 24 candidate ponds,
and before sampling you want to know whether those designs can recover a
specified forest association. This guide sets up that question on the
Ohio pond landscape from
[`vignette("v01-getting-started", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v01-getting-started.md).

The response is drawn directly from a covariance model. **These are new
statistical draws, not the SLiM SNPs or microsatellites.** They give a
fast check of recovery when the analysis model is correct, whereas SLiM
generates ancestry and mutations through a biological process that need
not obey the fitted likelihood.

The guide first runs one draw and one fit, then a reduced design sweep
that is small enough to compute here. One successful fit cannot
establish statistical power, interval coverage, or field sample size,
and the reduced sweep shows how to read the tables, not how many ponds a
real study needs.

## Keep the landscape and specify a new response

``` r

library(terradish)
library(terra)
data(ohio_ponds)
ponds <- ohio_ponds$ponds

# Reuse the forest context, full graph, and candidate pond locations.
# saveStack retains the raster needed when designs subset focal ponds.
x <- scale_covariates(c(unwrap(ohio_ponds$forest500),
                        unwrap(ohio_ponds$covariates)[["slope"]]))
surface <- conductance_surface(x, ponds[c("x", "y")],
  directions = 8, saveStack = TRUE)
c(candidate_ponds = length(surface$demes), resolution_m = res(x)[1])
#> candidate_ponds    resolution_m
#>              24             100

# A declared one-SD association, not an estimate from the SLiM data.
theta_true <- c(forest500 = 0.6)
tau_true <- 2
variance_true <- 1
```

**How to read the setup.** Each design selects ponds from the same 24
candidates while retaining routes through the full 100 m landscape. The
forest coefficient 0.6 implies a conductance ratio of `exp(0.6)`, about
1.82, per standard deviation of forest context. Fixing context at 500 m
isolates the site-design question from scale estimation.

The simulator uses

``` math
\Sigma=\tau E(\theta)+vI,\qquad
\nu S\sim\mathrm{Wishart}(\nu,\Sigma).
```

Here $`E`$ is graph covariance, $`\tau`$ weights it, and $`v`$ is
additional diagonal variance. The `sigma` argument of the simulation
call takes $`v`$ itself, but the fitted measurement parameter named
`sigma` is $`\log(v)`$. Neither is the Gaussian raster-smoothing scale.

Generating with `nu = 100` sets how noisy each simulated response is,
not how many SNPs would supply that information. The simulator requires
`nu` of at least the number of sampled ponds (24 here).

## Generate once and inspect recovery

``` r

# One simulated covariance among all 24 ponds, then one fit to it.
sim <- simulate_covariance_response(theta_true, ~ forest500, surface,
  tau = tau_true, sigma = variance_true, nu = 100, seed = 1)
control <- NewtonRaphsonControl(maxit = 200, ctol = 1e-8, ftol = 1e-8)
fit <- terradish(sim$covariance ~ forest500, surface,
  measurement_model = wishart_covariance, nu = 100,
  optimizer = "bfgs", control = control)
stopifnot(fit$convergence$code == 0,
          fit$fit$subproblem$convergence == 0)
rbind(generating = theta_true, estimated = coef(fit))
#>            forest500
#> generating 0.6000000
#> estimated  0.5924285
confint(fit)
#>               2.5 %    97.5 %
#> forest500 0.3257009 0.8591562
```

**How to read the output.** The estimated forest coefficient is 0.59,
against the generating 0.6, and its 95% interval (0.33 to 0.86) contains
the true value. Only a design sweep can estimate how often such
intervals do. When you run these calls, R warns “Removed unused spatial
covariates: slope” each time a formula leaves `slope` out. The warning
is harmless here, because `slope` stays in the raster stack for the
two-covariate candidate fitted below. This guide hides warnings in its
displayed output.

``` r

plot(fit, type = "fit")
```

![One simulation on the modeled site-contrast
scale.](precomputed/v10-simulation-design-recovery-plot-1.png)

One simulation on the modeled site-contrast scale.

**How to read the plot.** The plot centers both site dimensions, the
scale the Wishart likelihood fits. The upper cluster holds the 24
centered pond variances and the lower cluster the centered covariances
between ponds. The blue line marks equality. Most visual agreement comes
from separating variances from covariances, so judge the fit within the
lower cluster. `plot(fit, type = "marginal", data = surface)` shows the
fitted forest-conductance curve for comparison with `exp(0.6 * x)`.

## Compare site designs without changing the question

Before a design sweep, choose a recovery target, plausible effect sizes,
a range of information assumptions, and a computation budget. The sweep
below compares spatially spread (`"spacefill"`) and randomly selected
ponds. `sample_sizes` counts **ponds**, not animals per pond or loci, so
the helper does not simulate the benefit of collecting 15 versus 30
animals at a pond.

A uniform candidate can compete on likelihood even though it has no
conductance coefficients to recover. Use a one-sided `~1` formula for
that candidate in `fit_models`.

``` r

# A reduced sweep: 30 simulated responses per design keep this guide quick
# to build. Use nsim = 200 or more for a real study (see the fit count below).
# Both candidate models are fitted to the same response in each replicate.
sweep_seconds <- system.time(
  power <- covariance_response_power(
    theta = theta_true, formula = ~ forest500, data = surface,
    sample_sizes = c(12, 18, 24), strategies = c("spacefill", "random"),
    fit_models = list(forest = list(formula = ~ forest500),
                      forest_slope = list(formula = ~ forest500 + slope)),
    tau = tau_true, sigma = variance_true,
    nu = 100, nu_fit = 100, nsim = 30, n_designs = 2, seed = 905,
    optimizer = "bfgs", cores = 1, control = control)
)[["elapsed"]]

# Scenario-level summary: fitting success, surface recovery, model selection.
scenario <- power$summary[, c("strategy", "sample_size", "model", "n_replicates",
  "fit_rate", "conductance_power", "selected_AIC_rate")]
print(scenario[order(scenario$model, scenario$strategy, scenario$sample_size), ],
      digits = 2, row.names = FALSE)
#>   strategy sample_size        model n_replicates fit_rate conductance_power selected_AIC_rate
#>     random          12       forest           60     0.98              0.90             0.833
#>     random          18       forest           60     0.98              0.98             0.833
#>     random          24       forest           60     1.00              1.00             0.883
#>  spacefill          12       forest           30     0.90              0.87             0.733
#>  spacefill          18       forest           30     1.00              0.97             0.733
#>  spacefill          24       forest           30     1.00              1.00             0.967
#>     random          12 forest_slope           60     0.97              0.12             0.167
#>     random          18 forest_slope           60     0.98              0.35             0.150
#>     random          24 forest_slope           60     1.00              0.43             0.117
#>  spacefill          12 forest_slope           30     0.90              0.10             0.167
#>  spacefill          18 forest_slope           30     0.97              0.23             0.267
#>  spacefill          24 forest_slope           30     1.00              0.27             0.033
```

**How to read the scenario table.** `n_replicates` is the denominator of
every rate in its row, so read it first. Space-filling selection is
deterministic: each sample size has one space-filling design, evaluated
on `nsim = 30` simulated responses. `n_designs = 2` multiplies only the
random designs, which therefore have 60 replicates. At 24 ponds both
strategies use every candidate pond, so those rows describe the same
design and differ only through their simulated draws.

Read `fit_rate` next, because failed fits are part of the assessment,
not rows to discard. Here it ranges from 0.90 to 1.00 across all rows.
`conductance_power` is the fraction of replicates whose fitted surface
correlates with the generating surface above 0.9. For the `forest` model
with space-filling designs it is 0.87, 0.97, and 1.00 at 12, 18, and 24
ponds. Slope has no generating effect, so `selected_AIC_rate` shows how
often AIC prefers unneeded structure: with space-filling designs the
`forest_slope` model ranks first in 0.17, 0.27, and 0.03 of replicates
at the three sample sizes.

``` r

# Parameter-level summary for the forest coefficient (generating value 0.6).
recovery <- power$parameter_summary[, c("strategy", "sample_size", "model",
  "n_replicates", "power", "coverage", "bias", "rmse")]

# Monte Carlo standard error of each power estimate, from its own denominator.
recovery$mc_se <- sqrt(recovery$power * (1 - recovery$power) / recovery$n_replicates)
print(recovery[order(recovery$model, recovery$strategy, recovery$sample_size), ],
      digits = 2, row.names = FALSE)
#>   strategy sample_size        model n_replicates power coverage    bias rmse mc_se
#>     random          12       forest           60  0.47     0.95  0.0224 0.50 0.064
#>     random          18       forest           60  0.92     0.93  0.0323 0.19 0.036
#>     random          24       forest           60  1.00     0.97  0.0063 0.12 0.000
#>  spacefill          12       forest           30  0.20     0.77  0.0362 0.48 0.073
#>  spacefill          18       forest           30  0.70     0.87  0.1743 0.99 0.084
#>  spacefill          24       forest           30  0.97     1.00  0.0033 0.12 0.033
#>     random          12 forest_slope           60  0.47     0.92  0.0722 0.69 0.064
#>     random          18 forest_slope           60  0.93     0.97  0.0380 0.19 0.032
#>     random          24 forest_slope           60  1.00     0.98  0.0045 0.12 0.000
#>  spacefill          12 forest_slope           30  0.20     0.90  0.1195 0.55 0.073
#>  spacefill          18 forest_slope           30  0.63     0.83 -0.0065 0.23 0.088
#>  spacefill          24 forest_slope           30  0.97     1.00 -0.0020 0.12 0.033
```

**How to read the parameter table.** Each row describes the forest
coefficient under one design and one fitted model. `power` is the
fraction of replicates that detect the generating sign at the 0.05
level, and `coverage` is the fraction of intervals that contain 0.6. For
the `forest` model with space-filling designs, power is 0.20, 0.70, and
0.97 at 12, 18, and 24 ponds, with coverage of 0.77, 0.87, and 1.00. The
same model with random designs has power of 0.47 and 0.92 at 12 and 18
ponds. Root mean squared error for the space-filling `forest` rows is
0.48, 0.99, and 0.12.

The `mc_se` column is $`\sqrt{p(1-p)/B}`$, with $`B`$ taken from
`n_replicates`. Its largest value here is 0.088, so this reduced sweep
cannot resolve differences in power smaller than about 0.18 (two
standard errors). Treat smaller gaps between rows as noise, and increase
`nsim` before you rank designs that close.

**What the sweep says about the opening question.** Under these declared
assumptions, 12 ponds are too few: the `forest` model detects the
association in 0.20 of replicates with the space-filling design and 0.47
with random designs. The smallest sample size whose power exceeds 0.9 is
18 ponds for random designs and 24 ponds for the space-filling design.
That answer holds only for this effect size, this `nu`, and a correctly
specified model, so repeat the sweep across the plausible range of each
before you commit field effort.

**Why one space-filling row can stand out.** Each space-filling row
describes one design, not the strategy. Space-filling selection keeps
the ponds that are farthest apart (for 12 ponds, a median
nearest-neighbor distance of about 2.3 km, against about 1.4 km for a
random draw), and widely separated ponds share little covariance for the
forest coefficient to explain. A few weakly identified fits with wide
intervals can then dominate the row’s bias and error. The pooled
`random` rows average over several designs, and the space-filling rows
cannot. Use `n_designs` greater than 1 to see between-design variation
for random selection, and do not read one row as a verdict on a
strategy.

**What the sweep cost.** It fitted 540 models (3 sample sizes, 90
simulated responses each, 2 candidate models) in about 10 minutes on one
core of the machine that built this guide. The same call with
`nsim = 200` fits 3,600 models and takes roughly seven times as long.
Start with `nsim = 5` to check runtime and failures, then increase
replication.

The tables carry more columns than the two prints show:

| Quantity | Meaning | Decision it supports |
|----|----|----|
| `n_replicates` | Number of attempted fits | How many attempts contribute to power? |
| `fit_rate` | Fraction of attempts with usable fits | How often did both optimizations converge with an identified fit? |
| `n_likelihood_eligible`, `n_surface_recovery_available` | Counts with a comparable AIC and a usable surface correlation | How many fits inform selection and surface recovery? |
| Parameter `power` | Fraction of attempts detecting the generating sign at the stated threshold | Is the specified association detected often enough? |
| `correct_sign_rate`, `significant_rate` | The two parts of `power`: the right sign, and significance | Does low power come from wrong signs or wide intervals? |
| `all_parameter_power` | Fraction of replicates detecting every generating parameter at once | Is the whole specified model recovered? |
| `bias`, `rmse` | Average signed error and root mean squared error | Are estimates accurate as well as detectable? |
| `coverage` | Fraction of attempts that produced an interval containing the generating value | How often did both fitting and interval estimation succeed? |
| `n_intervals`, `coverage_given_interval` | Count of usable intervals and their coverage | How often did the reported intervals cover the generating value? |
| `conductance_power` | Fraction recovering the spatial surface above the specified correlation threshold | Is the fitted surface pattern recovered? |
| `mean_conductance_cor` | Average correlation between fitted and generating surfaces | How close is the typical fitted surface? |
| `selected_AIC_rate`, `selected_AICc_rate` | Frequency a candidate ranks first among the candidates that fitted | Does model comparison favor the generating association? |
| `n_selection_complete` | Replicates in which every candidate fitted | Did a candidate win only because a competitor failed? |

Failed or unidentified fits count as non-detections in parameter power.
Bias and RMSE use available estimates. Read `n_intervals` with
`coverage_given_interval` so failures to obtain an interval are visible.
High nominal power with poor coverage is not a sound design. Surface
correlation measures relative spatial pattern, not absolute conductance
or movement.

## Separate data information from assumed precision

`nu` sets the variability of the generated data, and `nu_fit` sets the
information assumed when fitting. Raising only `nu_fit` narrows reported
intervals without improving the data. Compare the two explicitly:

``` r

# One design (18 space-filling ponds), fitted twice to the same draws:
# once with the generating nu, once assuming ten times the information.
design <- list(theta = theta_true, formula = ~ forest500, data = surface,
  sample_sizes = 18, strategies = "spacefill",
  tau = tau_true, sigma = variance_true, nu = 100,
  nsim = 50, seed = 905, optimizer = "bfgs", cores = 1, control = control)
matched <- do.call(covariance_response_power, design)
overstated <- do.call(covariance_response_power,
  c(design, list(nu_fit = 1000)))
information <- rbind(matched = matched$parameter_summary,
                     overstated = overstated$parameter_summary)
print(information[, c("n_replicates", "fit_rate", "power", "coverage",
                      "mean_estimate", "rmse")], digits = 3)
#>            n_replicates fit_rate power coverage mean_estimate  rmse
#> matched              50     0.96  0.78     0.88         0.625 0.252
#> overstated           50     0.96  0.96     0.42         0.625 0.252
```

**How to read this comparison.** Both runs use the same seed, so they
fit the same 50 simulated responses. Assuming ten times the information
changes power from 0.78 to 0.96 and coverage from 0.88 to 0.42, while
the mean estimate is 0.625 and 0.625. Overstated precision narrows the
intervals without moving the estimates, so compare recovery, coverage,
and fitting success together. Neither setting establishes the effective
`nu` of the bundled SNP panel.

## What can you take to the field?

Report performance across plausible weak and strong associations instead
of choosing the scenario that makes the smallest sample sufficient. For
a proportion estimated from $`B`$ independent replicates, approximate
Monte Carlo standard error is $`\sqrt{p(1-p)/B}`$. Take $`B`$ from the
`n_replicates` column of the row you are reading: with $`p=0.8`$ the
error is about 0.073 for 30 replicates, 0.052 for 60, and 0.028 for 200.
Reused site designs add another layer to consider when summarizing
uncertainty across a sweep.

Save settings, seeds, all fit outcomes, package versions, and the
complete assessment object. Keep graph resolution, buffer, and forest
scaling fixed when comparing site counts. If the goal includes choosing
a scale or spline complexity, simulate and evaluate that selection
procedure too.

## Quick reference: one draw, one fit, one small sweep

``` r

library(terradish)
library(terra)
data(ohio_ponds)

# 1. Keep the full landscape and every candidate site in one graph.
x <- scale_covariates(c(unwrap(ohio_ponds$forest500),
                        unwrap(ohio_ponds$covariates)[["slope"]]))
graph <- conductance_surface(x, ohio_ponds$ponds[c("x", "y")], directions = 8)
ctl <- NewtonRaphsonControl(maxit = 200, ctol = 1e-8, ftol = 1e-8)

# 2. Draw one response under declared values and check that one fit recovers it.
sim <- simulate_covariance_response(c(forest500 = 0.6), ~ forest500, graph,
  tau = 2, sigma = 1, nu = 100, seed = 1)
fit <- terradish(sim$covariance ~ forest500, graph,
  measurement_model = wishart_covariance, nu = 100,
  optimizer = "bfgs", control = ctl)
confint(fit)                 # does the interval contain 0.6?

# 3. Sweep sample sizes and strategies; start small, then raise nsim.
power <- covariance_response_power(
  theta = c(forest500 = 0.6), formula = ~ forest500, data = graph,
  sample_sizes = c(12, 18, 24), strategies = c("spacefill", "random"),
  fit_models = list(forest = list(formula = ~ forest500),
                    forest_slope = list(formula = ~ forest500 + slope)),
  tau = 2, sigma = 1, nu = 100, nu_fit = 100,
  nsim = 5, n_designs = 2, seed = 905,
  optimizer = "bfgs", cores = 1, control = ctl)
power$summary                # n_replicates and fit_rate first
power$parameter_summary      # power, coverage, bias, and rmse per design
```

## Summary of key functions

| Function | Purpose |
|----|----|
| [`conductance_surface()`](https://wpeterman.github.io/terradish/dev/reference/conductance_surface.md) | Retain the landscape and candidate focal sites |
| [`simulate_covariance_response()`](https://wpeterman.github.io/terradish/dev/reference/simulate_covariance_response.md) | Draw one response under declared statistical assumptions |
| [`terradish()`](https://wpeterman.github.io/terradish/dev/reference/terradish.md) | Fit and inspect one draw before a larger assessment |
| [`covariance_response_power()`](https://wpeterman.github.io/terradish/dev/reference/covariance_response_power.md) | Compare recovery across specified sampling designs |

## See also

- [`vignette("v01-getting-started", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v01-getting-started.md):
  the SLiM deme example and matched marker panels.
- [`vignette("v02-wishart-covariance", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v02-wishart-covariance.md):
  response geometry and effective information.
- [`vignette("v04-model-comparison", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v04-model-comparison.md):
  selection and prediction are different assessments.
- [`vignette("v08-ibe-ibr-workflow", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v08-ibe-ibr-workflow.md):
  a simulated response with a known environmental component.
- [`vignette("v11-large-landscapes", package = "terradish")`](https://wpeterman.github.io/terradish/dev/articles/v11-large-landscapes.md):
  solver settings when a design sweep requires many fits.
