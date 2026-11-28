# terradish method audit changes

Baseline is 9117a7dc5beeb446d68668ac0b5fadda4d14cb15 (terradish 1.1.1). This record tracks the implementation of the 25 November 2026 package audit. The development NEWS records user-facing changes. It follows the numbered findings and retains validation results by phase.

| Phase | Findings | Scope |
| --- | --- | --- |
| 1 | 1–5, 13, 17 | Site and raster identity, response support, named parameters and units, formula environments, and endpoint validation |
| 2 | 9–11, 14, 16 | Inference, model comparison, checkpoint safety, profile constraints, and portable fitted objects |
| 3 | 6–8, 15 | Fitted responses, surfaces, transformed and categorical marginal effects, and plots |
| 4 | 12, 18–23 | Simulation, approximation, grid and scale results, and workflow diagnostics |
| 5 | All | Roxygen, generated help, guide source and rendered copies, pkgdown, and exact archive validation |

## Phase 1

- Graphs check site identity and the CRS of supplied point vectors. Ordered site labels and positional compatibility are explicit.
- Finite symmetric observations are checked on their modeled scale. Negative Gaussian pair observations and positive-semidefinite Wishart contrasts of reduced rank are admitted. Materially indefinite contrasts are rejected.
- Graph masks and numeric scaling preserve terra category tables. Built-in continuous smoothing rejects nominal layers.
- Public Gaussian grids use map units as in the fitted object. Internal units remain an explicit option. Theta names determine order when supplied.
- Gaussian factories bind raster values and geometry. A packed reference stack supports serialization. Focal-only subsets reuse the same raster.
- Formula helpers keep the original environment. Pairwise covariates carry available site IDs and guard reserved names and finite transforms.
- The grid changes landed in this phase because unit conversion, candidate evaluation, and deterministic worker behavior share the same entry points.

## Finding-by-finding change record

| Audit | Resulting behavior | Regression coverage |
| --- | --- | --- |
| 1. Site identity | Point vectors check known CRS. Explicit coordinate IDs, response labels, and endpoint IDs are checked in order. Returned focal matrices retain identifiers. | input-contracts, graph-constructor, terra-workflow |
| 2. Response support | Shared finite and symmetric matrix ingress. Wishart covariance uses contrast PSD and generalized Wishart uses squared-Euclidean support. Caches validate the entries they describe. | input-contracts, distance-response, wishart-contrasts, analytic-derivatives |
| 3. Raster categories | Read terra's code and active label columns by position. Preserve categories through numeric scaling and masks. Reject duplicate layer names and empty active domains. | input-contracts, layer-scaling, graph-constructor |
| 4. Theta units | Named starts and grids align to the fitted design. External sigma uses map units. Explicit internal units remain available. | input-contracts, gaussian-alignment, power-gaussian-units |
| 5. Gaussian graph identity | Bind a factory to its raster and geometry. Keep a portable packed stack and check projected units on new graphs. | input-contracts, method-contracts, new-surface-prediction |
| 6. Fit diagnostic | Use the modeled genetic response and an equality line. Select resistance geometry explicitly. Center covariance by default. | method-contracts, plot-default-fallback, wishart-covariance |
| 7. Response curves | Common mean calculation uses fitted slopes, nugget and environmental terms. Reuse the model's solver settings. Distinguish mean uncertainty from predictive dispersion. | method-contracts, gaussian-scale-conductance, s3-methods |
| 8. Marginal transforms | Use the stored model frame, spline basis and/or smoothing context. Verify original raster alignment before back-transforming axes. | method-contracts, s3-methods, spline-reuse |
| 9. Scale profiles | Reuse recorded constraints and settings. Reevaluate the center under the same fitting path. | method-contracts, amphibian-cv-regressions, executable Gaussian guide |
| 10. Comparison | AIC and BIC handle multiple fits. Verify response and graph identity, including slim fits. Reject extra anova candidates and distinguish nonconverged rows. | method-contracts, model-selection, convergence-guards |
| 11. CV checkpoints | Bind graph, values, settings, and models to the checkpoint. Replace a complete file by rename. Retry failed rows explicitly. | method-contracts, cv-contracts, amphibian-cv-regressions |
| 12. Simulation | Add Gaussian and contrast-Wishart draws. Preserve diagnostic permutations with per-draw admissibility. Handle singular Wishart scales on their positive-variance subspace. | method-contracts, removed-dead-options, wishart-covariance |
| 13. Environmental roles | Reject reserved or repeated MLPE names and unusable endpoint values. Link IBE ratios and kernel boundary flags to measurement family. | input-contracts, core-inference, environmental-kernels |
| 14. Inference | Assess observed information once per return path. Keep estimates with missing limits and a reason where necessary. Report both optimizer codes. | method-contracts, core-inference, nuisance-variance-boundaries |
| 15. Surface and factors | Support fractional levels and raster-free geometry. A uniform fit returns unit conductance. Categorical plots show one estimate per level. | method-contracts, terra-workflow, new-surface-prediction |
| 16. Fitted-object storage | Typed conditions for dropped responses or models. Continue scale plots, parametric simulation and supported effect contrasts using retained fields. Add inference dispatch for legacy radish classes. | method-contracts, fit-storage, legacy-wrappers |
| 17. Formula environments | Preserve the defining environment across fitting, grids, CV, standalone scale search, profiles and power. | input-contracts, cv-contracts, settings-assessment |
| 18. Landmark subsets | Subset measurement covariates with response and sites, then restore the full specification for exact refinement. | method-contracts, landmark-approximation |
| 19. Grid outcomes | Record failures by candidate, including nuisance convergence. Eliminate the random template and use independent starts across worker splits. | input-contracts, parallel, session-state |
| 20. Scale search | Preserve a common raster geometry, retain failed candidate reasons, and select an eligible fit. Settings probes report both convergence codes. | method-contracts, scale-optim, settings-assessment |
| 21. Covariance power | Permit uniform candidates for likelihood comparison. Count eligible fits, usable surface recoveries, and available intervals. Report both coverage across attempts and coverage conditional on an interval. | method-contracts, covariance-response-power, nu-fit-power |
| 22. Leverage | Label dimensions and record why each leverage array is absent. Gaussian predictor derivatives still require an explicit extension. | s3-methods, gaussian-scale-conductance, analytical derivative tests |
| 23. Available operations | Document method requirements. Grid and scale searches gain compact print and summary methods. Conditions and returned status identify unavailable operations. | input-contracts, method-contracts, generated help and pkgdown |

## Deliberate statistical choices

- Permit finite negative observations for Gaussian pairwise models. Preserve a zero diagonal in the returned modeled distance matrices.
- Check Wishart geometry on site contrasts. Rank deficiency in the observed response is allowed. The optimizer still requires a valid model covariance.
- Marginal bands quantify the fitted mean. Gaussian marginal curves hold scale parameters fixed. Covariance fit and marginal plots use centered site contrasts by default, with an explicit full-matrix view.
- Keep absolute likelihoods within their own family and effective Wishart information. Repeated CV standard errors describe the resamples.
- Preserve current native solver safeguards and optimizer tolerances. The reference figures use deterministic inputs. Reported intervals or fits that cannot be interpreted carry a reason.

## Findings during validation

The R 4.3.1 compatibility run failed ordinary MLPE in all seven conductance
designs at the sparse crossproduct in the nuisance profile. The profile now
calls the Matrix generic for the sparse incidence matrix. The regression
covers the finite profile and its objective against the measurement model.
Two sparse-matrix test references now call the Matrix methods explicitly
so the same assertions run on R 4.3.

A saved Gaussian covariance fit exposed two stalled fixed-scale refits.
Retries now use the last fitted coefficients or a nearby converged grid
point. Every accepted point still requires both convergence codes to be
zero. Profiles retain refit counts or return the terminal optimizer reason.

## Package and website maintenance

The changes start from the audited 1.1.1 candidate. Entries are under the development heading in NEWS. The preview uses pkgdown development mode. The release instructions in AGENTS.md govern version selection and deployment.

The Ubuntu release-R CI workflow runs the compatibility matrix against the library that R CMD check installed and attaches its TSV. The seven designs cover continuous, nominal, mixed, masked, spline, mixed spline, and Gaussian raster inputs. Each is fit with seven measurement specifications. The script requires the full set of returns and at least 46 of the 49 fits converged in both optimizations, and it prints fit convergence and individual condition messages. A failure there does not skip the later guide rebuild. An Ubuntu R 4.3 job covers the oldest R that DESCRIPTION allows. Unit tests cover explicit limitations and edge cases separately.


## Validation of the final source archive

The frozen `terradish_1.1.1.tar.gz` has SHA-256
`ec80d2d779653998a9e1dbd81694f065f5a226dba738e5185adf6926b9b8d389`.
The audit used the same archive on all three runtimes. The archive contains
the package and rebuilt vignettes. The source manifest also covers the
development files and CI workflow.

| Runtime | Main dependency versions | Errors, warnings, notes in `R CMD check --as-cran --no-manual` | Method matrix |
| --- | --- | --- | --- |
| Windows R 4.6.2 | terra 1.9-50, Matrix 1.7-6, landgraph 0.0.4 | 0, 0, 0 | 1,092 returns, including 252 rendered plots |
| Windows R 4.3.1 | terra 1.8-54, Matrix 1.6-5, landgraph 0.0.3 | 0, 0, 4 | 1,092 returns, including 252 rendered plots |
| Ubuntu R 4.5.2 | terra 1.8-93, Matrix 1.7-4, landgraph 0.0.3 | 0, 0, 3 | 1,092 returns, including 252 rendered plots |

The R 4.3.1 notes cover incoming archive information, installed size, time
verification, and ORCID formatting in the `Author` field generated by a
newer R. The Ubuntu notes cover incoming archive information, time
verification, and a flag from that installation's `CXXFLAGS`. Each check
ran examples, `\donttest` examples, tests, and vignette rebuilding. Remote
CRAN incoming checks were disabled for the local runs.

The extended installed-package suite on Windows R 4.6.2 passed 2,058
expectations with no failures, errors, or warnings. The single skip
covered the source-only worker setup. A separate source run passed that
test, and the installed suite passed the complementary serial and PSOCK
grid and distance checks.

The same 46 of 49 fits converged in both optimizers on each runtime. The
three stalled cases were least squares with mixed log-linear conductance,
plain MLPE with mixed spline conductance, and environmental MLPE with
mixed spline conductance. Their summaries and plots returned with fitting
diagnostics. The original Windows audit recorded 33 plot errors on this
matrix. The final run rendered every requested plot.

The original workflow probes confirmed landmark refinement with MLPE
covariates and Wishart kernels, a saved Gaussian covariance profile, and a
Gaussian MLPE profile with an unconstrained negative slope. Data outside
the modeled support and an unseen land-cover level produced explicit R
errors. The legacy probe tried to coerce the uniform grid result to a
numeric vector. A follow-up checked its `distance` and `conductance`
components and confirmed equivalence with a zero-coefficient surface.

### Help, guides, and site

Roxygen 8.0.0 regenerated the help. The nine computational guides were
knitted, and Guide 07 was knitted again after the profile retry changes.
The two copies of Guide 09 matched. Guide 10's simulation sweep produced
the displayed columns before the additive coverage fields were introduced.
The revised denominator text is in both copies. Regression tests cover the
new fields.

`pkgdown::check_pkgdown()` passed and pkgdown 2.2.1 built the development
preview, including all 12 guides, reference pages, redirects, and NEWS.
The build log records Pandoc messages about TeX conversion. Inspection
confirmed the affected worked examples in the final output and checked
the rendered MathML in Guides 02, 09, and 12.

### Reproducing the checks

From the parent directory of a staged copy named `terradish`, build and
check the distribution used for examples and testing.

```sh
R CMD build --no-manual terradish
R CMD check --as-cran --no-manual terradish_1.1.1.tar.gz
Rscript --vanilla terradish/dev/method-audit/compatibility.R terradish.Rcheck compatibility-results.tsv
```

The evidence directory, kept outside the repository, holds the archive,
source checksums, check logs, compatibility TSVs,
workflow receipts, reproduction scripts, and the pkgdown preview under
`pkgdown/dev`. The source checksums were captured before this validation
record was appended. Hosted CI and macOS execution remain pending.
