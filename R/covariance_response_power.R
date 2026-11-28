#' Simulation-based power and parameter recovery for sampling designs
#'
#' Runs a fast simulation study for covariance-response \code{terradish} fits.
#' Candidate sampling designs are created by subsetting the focal sites in an
#' existing \code{\link{conductance_surface}} object, responses are generated
#' with \code{\link{simulate_covariance_response}}, and one or more candidate
#' conductance models are refit to each simulated covariance matrix.
#' Gaussian smoothing widths are simulated and reported in map units.
#'
#' @param theta True conductance parameters. By default these are interpreted on
#'   the same external scale returned by \code{coef()} for fitted
#'   \code{terradish} models. For most conductance models the internal and
#'   external scales are identical. For
#'   \code{\link{gaussian_smoothed_loglinear_conductance}}, the external scale
#'   reports \code{sigma.*} parameters in map units.
#' @param formula Formula for the true conductance model. The left hand side,
#'   if supplied, is ignored.
#' @param data A \code{\link{conductance_surface}} object containing all
#'   candidate focal sites.
#' @param sample_sizes Integer vector of focal sample sizes to assess.
#' @param strategies Sampling strategies. Supported values are
#'   \code{"spacefill"}, \code{"random"}, and \code{"sequential"}.
#' @param conductance_model Conductance-model factory used to simulate the true
#'   response.
#' @param fit_models Optional named list of candidate models to refit. Each
#'   element may contain \code{formula}, \code{conductance_model}, \code{theta},
#'   \code{optimizer}, \code{control}, \code{solver}, \code{solver_control},
#'   \code{approximation}, \code{approximation_control}, \code{nonnegative},
#'   and \code{leverage}. When omitted, the true model is refit.
#' @param tau Nonnegative scaling applied to the conductance-implied covariance
#'   matrix during simulation.
#' @param sigma Nonnegative nugget variance added to the covariance diagonal
#'   during simulation, on its natural (variance) scale. The fitted Wishart
#'   \code{sigma} is the logarithm of this quantity.
#' @param nu Effective Wishart information used to simulate the response.
#'   Larger values reduce simulated sampling noise. The fitting value defaults
#'   to it through \code{nu_fit = nu}; neither is an estimate
#'   of information from real data. Report a sensitivity analysis rather than
#'   substituting the marker count. Simulation requires \code{nu} to be at
#'   least the largest assessed covariance-matrix dimension.
#' @param nsim Number of covariance-response simulations per sampling design.
#' @param n_designs Number of independent site designs per sample size for
#'   the \code{"random"} strategy. Deterministic strategies are evaluated once.
#' @param seed Optional random seed for reproducible site and response
#'   simulation.
#' @param theta_scale Is \code{theta} supplied on the \code{"external"} or
#'   \code{"internal"} conductance-model scale?
#' @param effect_parameters Optional character vector of parameters used in the
#'   all-effects recovery summary. Defaults to the nonzero true parameters.
#' @param alpha Significance level for Wald-style parameter recovery summaries.
#' @param conductance_cor_threshold Threshold used for the conductance-surface
#'   recovery summary.
#' @param optimizer,control,solver,solver_control,approximation,approximation_control,nonnegative,leverage,cores
#'   Defaults passed to \code{\link{terradish}} for candidate models unless a
#'   model-specific value is supplied in \code{fit_models}.
#' @param verbose Logical; print progress messages?
#'
#' @details
#' This helper avoids forward-time genetic simulation. It assumes a proposed
#' conductance surface and draws covariance responses from the same Wishart
#' likelihood fitted by \code{\link{wishart_covariance}}. That makes it useful
#' for approximate power and sample-size screening before investing in slower
#' individual-based simulations.
#'
#' Sampling designs are efficient because the raster graph is not rebuilt for
#' each sample size. The helper subsets \code{data$demes} and the corresponding
#' right-hand-side columns, so all candidate designs share the same graph,
#' covariate matrix, and conductance-model basis expansion.
#'
#' Fits that land on the no-signal boundary are retained as non-detections in
#' parameter-level power summaries. Their coefficient estimates and standard
#' errors are reported as \code{NA}, matching explicit fitting failures.
#'
#' For spline conductance models, individual basis coefficients are not usually
#' the most interpretable recovery target. Inspect \code{parameter_summary} for
#' basis-level behavior, but prefer \code{summary$conductance_power},
#' \code{summary$mean_conductance_cor}, and model-selection rates when judging
#' whether the non-linear conductance surface was recovered.
#'
#' A uniform candidate can contribute to likelihood selection. Its
#' coefficient and surface recovery entries are unavailable. Read
#' \code{likelihood_eligible} and \code{surface_recovery_available} in the
#' replicate table before interpreting recovery rates. The scenario summary
#' counts the eligible likelihoods and usable surface correlations. Surface
#' recovery is also unavailable when the generating surface is uniform, because
#' it has no spatial pattern to recover.
#'
#' Each replicate selects the best candidate among those with a finite
#' criterion, so a candidate can win because a competitor failed.
#' \code{selection_complete} in the replicate table and
#' \code{n_selection_complete} in the summary identify the replicates in which
#' every candidate had a finite AIC. When \code{n_selection_complete} is below
#' \code{n_replicates}, read \code{selected_AIC_rate} and
#' \code{selected_AICc_rate} with that in mind.
#'
#' Parameter power and \code{coverage} use all attempted replicates.
#' Failed fits and unavailable intervals contribute zero to those rates.
#' \code{parameter_results$interval_available} identifies usable Wald
#' intervals. The parameter summary reports their count in \code{n_intervals}
#' and their coverage in \code{coverage_given_interval}. That coverage is
#' missing when no interval is available.
#'
#' @return An object of class \code{"terradish_covariance_power"} containing:
#' \describe{
#'   \item{\code{results}}{One row per fitted model and simulated response.}
#'   \item{\code{summary}}{Scenario-level fit, model-selection, and
#'     conductance-recovery summaries.}
#'   \item{\code{parameter_results}}{One row per assessed parameter and
#'     simulation replicate.}
#'   \item{\code{parameter_summary}}{Parameter-level power, bias, RMSE, and
#'     coverage summaries.}
#'   \item{\code{settings}}{Simulation settings and true parameters, including
#'     \code{nu} for simulation and \code{nu_fit} for inference.}
#' }
#' Power and coverage are internal to the assumed response model. Matching
#' simulation and fitting values cannot diagnose incorrect information in a
#' real data set. Nonconverged fits count as failed fits and non-detections;
#' both outer and final nuisance optimization must record code 0. Missing
#' convergence diagnostics also count as failed fits.
#' Inspect \code{fit_rate} before interpreting power or coverage.
#'
#' @seealso \code{\link{simulate_covariance_response}},
#'   \code{\link{print.terradish_covariance_power}}
#'
#' @family simulation and study design
#'
#' @examples
#' \donttest{
#' # Coarsened: a power sweep refits many times, so cell count is the
#' # dominant cost. Use the full resolution for a real design study.
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' coords <- terra::unwrap(melip.coords)
#' names(covariates) <- c("altitude", "forestcover")
#' # Coarsened so the example runs quickly; name layers, then scale.
#' covariates <- scale_covariates(terra::aggregate(covariates, fact = 3,
#'                                                 na.rm = TRUE))
#' # Keep one site per raster cell (some melip sites share a cell).
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' coords <- coords[keep]
#' Fst <- melip.Fst[keep, keep]
#' surface <- conductance_surface(covariates, coords)
#'
#' spline_model <- smooth_loglinear_conductance(
#'   ~ forestcover + s(altitude, df = 4), surface$x)
#' theta <- attr(spline_model, "default")
#' theta["forestcover"] <- -0.15
#' theta[grepl("^s\\(altitude\\)", names(theta))] <-
#'   c(-0.65, 1.1, -0.9, 0.45)
#'
#' gaussian_model <- gaussian_smoothed_loglinear_conductance(
#'   surface, scale_vars = "altitude")
#'
#' power <- covariance_response_power(
#'   theta = theta,
#'   formula = ~ forestcover + s(altitude, df = 4),
#'   data = surface,
#'   sample_sizes = c(8, 12),
#'   strategies = "spacefill",
#'   conductance_model = smooth_loglinear_conductance,
#'   fit_models = list(
#'     spline = list(formula = ~ forestcover + s(altitude, df = 4),
#'                   conductance_model = smooth_loglinear_conductance),
#'     gaussian = list(formula = ~ altitude + forestcover,
#'                     conductance_model = gaussian_model)
#'   ),
#'   tau = 0.8,
#'   sigma = 0.12,
#'   nu = 150,
#'   nsim = 3,          # raise to 200+ for a real power estimate
#'   n_designs = 1,
#'   seed = 1,
#'   control = NewtonRaphsonControl(maxit = 12, verbose = FALSE)
#' )
#' power$summary
#' power$parameter_summary
#' }
#'
#' @export
#' @param nu_fit Effective Wishart degrees of freedom used to fit each
#'   simulation. Defaults to the generating \code{nu}. Increasing this value
#'   narrows fitted intervals without adding independent information. Compare
#'   coverage as well as power when exploring this sensitivity.
covariance_response_power <- function(theta,
                                      formula,
                                      data,
                                      sample_sizes,
                                      strategies = c("spacefill", "random"),
                                      conductance_model = loglinear_conductance,
                                      fit_models = NULL,
                                      tau = 1,
                                      sigma = 0,
                                      nu,
                                      nsim = 20L,
                                      n_designs = 1L,
                                      seed = NULL,
                                      theta_scale = c("external", "internal"),
                                      effect_parameters = NULL,
                                      alpha = 0.05,
                                      conductance_cor_threshold = 0.9,
                                      optimizer = c("auto", "newton", "bfgs"),
                                      control = NewtonRaphsonControl(maxit = 8,
                                                                     verbose = FALSE),
                                      solver = c("auto", "direct", "amg"),
                                      solver_control = NULL,
                                      approximation = c("none", "landmark",
                                                        "coarse_raster"),
                                      approximation_control = NULL,
                                      nonnegative = TRUE,
                                      leverage = FALSE,
                                      cores = 1L,
                                      verbose = FALSE,
                                      nu_fit = nu)
{
  # Raise the unused-covariate warning once for this call, not once per
  # internal refit (see .unused_covariate_state).
  .unused_covariate_scope_open()
  on.exit(.unused_covariate_scope_close(), add = TRUE)
  stopifnot(inherits(formula, "formula"))
  if (length(nu_fit) != 1L || !is.finite(nu_fit) || nu_fit <= 0)
    stop("`nu_fit` must be finite and positive.", call. = FALSE)
  stopifnot(inherits(data, c("terradish_graph", "radish_graph")))
  stopifnot(inherits(conductance_model,
                     c("terradish_conductance_model_factory",
                       "radish_conductance_model_factory")))
  stopifnot(length(cores) == 1L, is.numeric(cores), cores >= 1)
  stopifnot(is.numeric(nsim), length(nsim) == 1L, nsim >= 1)
  stopifnot(is.numeric(n_designs), length(n_designs) == 1L, n_designs >= 1)
  stopifnot(is.numeric(alpha), length(alpha) == 1L,
            is.finite(alpha), alpha > 0, alpha < 1)
  stopifnot(is.numeric(conductance_cor_threshold),
            length(conductance_cor_threshold) == 1L,
            is.finite(conductance_cor_threshold),
            conductance_cor_threshold >= -1,
            conductance_cor_threshold <= 1)
  theta_scale <- match.arg(theta_scale)
  optimizer <- match.arg(optimizer)
  solver <- match.arg(solver)
  approximation <- match.arg(approximation)
  strategies <- match.arg(strategies,
                          c("spacefill", "random", "sequential"),
                          several.ok = TRUE)

  n_focal <- length(data$demes)
  sample_sizes <- unique(as.integer(sample_sizes))
  if (!length(sample_sizes))
    stop("`sample_sizes` must contain at least one value.", call. = FALSE)
  if (any(is.na(sample_sizes)) || any(sample_sizes < 2L))
    stop("`sample_sizes` must contain integers of at least 2.", call. = FALSE)
  if (any(sample_sizes > n_focal))
    stop("`sample_sizes` cannot exceed the number of focal sites in `data`.",
         call. = FALSE)

  rhs <- .covariance_power_rhs_formula(formula)
  if (!length(attr(terms(rhs), "term.labels"))) conductance_model <- loglinear_conductance
  .validate_conductance_graph(conductance_model, data)
  true_model <- conductance_model(rhs, data$x)
  theta_info <- .covariance_power_theta(
    theta = theta,
    conductance_model = true_model,
    theta_scale = theta_scale
  )
  theta_external <- theta_info$external
  theta_internal <- theta_info$internal
  true_conductance <- true_model(theta_internal)$conductance

  if (is.null(effect_parameters))
    effect_parameters <- names(theta_external)[is.finite(theta_external) &
                                                 theta_external != 0]
  effect_parameters <- unique(effect_parameters)

  model_specs <- .covariance_power_model_specs(
    fit_models = fit_models,
    formula = formula,
    conductance_model = conductance_model,
    data = data
  )

  if (!is.null(seed))
    set.seed(seed)

  results <- list()
  parameter_results <- list()
  result_i <- 0L
  parameter_i <- 0L
  scenario_id <- 0L

  for (sample_size in sample_sizes)
  {
    for (strategy in strategies)
    {
      design_count <- if (identical(strategy, "random"))
        as.integer(n_designs)
      else
        1L

      for (design in seq_len(design_count))
      {
        scenario_id <- scenario_id + 1L
        design_seed <- .covariance_power_next_seed()
        idx <- .covariance_power_indices(
          data = data,
          n_focal = n_focal,
          sample_size = sample_size,
          strategy = strategy,
          seed = design_seed
        )
        subset_data <- .covariance_power_subset_graph(data, idx)

        for (sim_id in seq_len(as.integer(nsim)))
        {
          sim_seed <- .covariance_power_next_seed()
          if (isTRUE(verbose))
            message("sample_size=", sample_size,
                    " strategy=", strategy,
                    " design=", design,
                    " sim=", sim_id)

          sim <- simulate_covariance_response(
            # The simulator converts map-unit Gaussian widths to cell units.
            theta = theta_external,
            formula = formula,
            data = subset_data,
            conductance_model = conductance_model,
            tau = tau,
            sigma = sigma,
            nu = nu,
            nsim = 1L,
            seed = sim_seed,
            cores = cores
          )
          genetic_cov <- sim$covariance

          fit_rows <- list()
          fit_objects <- vector("list", length(model_specs))
          names(fit_objects) <- names(model_specs)

          for (model_name in names(model_specs))
          {
            spec <- model_specs[[model_name]]
            fit_formula <- .covariance_power_response_formula(spec$formula)
            fit_env <- new.env(parent = environment(fit_formula))
            fit_env$genetic_cov <- genetic_cov
            environment(fit_formula) <- fit_env

            fit_args <- list(
              formula = fit_formula,
              data = subset_data,
              conductance_model = spec$conductance_model,
              measurement_model = wishart_covariance,
              nu = nu_fit,
              theta = .covariance_power_spec_value(spec, "theta", NULL),
              leverage = .covariance_power_spec_value(spec, "leverage",
                                                       leverage),
              nonnegative = .covariance_power_spec_value(spec, "nonnegative",
                                                         nonnegative),
              optimizer = .covariance_power_spec_value(spec, "optimizer",
                                                       optimizer),
              control = .covariance_power_spec_value(spec, "control",
                                                     control),
              cores = cores,
              solver = .covariance_power_spec_value(spec, "solver", solver),
              solver_control = .covariance_power_spec_value(
                spec, "solver_control", solver_control),
              approximation = .covariance_power_spec_value(
                spec, "approximation", approximation),
              approximation_control = .covariance_power_spec_value(
                spec, "approximation_control", approximation_control)
            )

            elapsed_start <- proc.time()[["elapsed"]]
            fit <- tryCatch(
              suppressWarnings(do.call(terradish, fit_args)),
              error = function(e) e
            )
            elapsed <- proc.time()[["elapsed"]] - elapsed_start

            if (inherits(fit, "error"))
            {
              fit_status <- paste("ERROR:", conditionMessage(fit))
              fit_row <- .covariance_power_result_row(
                scenario_id = scenario_id,
                strategy = strategy,
                sample_size = sample_size,
                design = design,
                simulation = sim_id,
                model = model_name,
                status = fit_status,
                elapsed = elapsed,
                n_focal = sample_size,
                n_pairs = sample_size * (sample_size - 1L) / 2,
                fit = NULL,
                true_conductance = true_conductance,
                conductance_cor_threshold = conductance_cor_threshold
              )
              fit_rows[[model_name]] <- fit_row
              common_parameters <- intersect(effect_parameters,
                                             spec$parameter_names)
              if (length(common_parameters))
              {
                for (parameter in common_parameters)
                {
                  parameter_i <- parameter_i + 1L
                  parameter_results[[parameter_i]] <-
                    .covariance_power_parameter_row(
                      fit_row = fit_row,
                      parameter = parameter,
                      true = theta_external[[parameter]],
                      estimate = NA_real_,
                      se = NA_real_,
                      alpha = alpha
                    )
                }
              }
              next
            }

            fit_objects[[model_name]] <- fit
            fit_row <- .covariance_power_result_row(
              scenario_id = scenario_id,
              strategy = strategy,
              sample_size = sample_size,
              design = design,
              simulation = sim_id,
              model = model_name,
              status = "OK",
              elapsed = elapsed,
              n_focal = sample_size,
              n_pairs = sample_size * (sample_size - 1L) / 2,
              fit = fit,
              true_conductance = true_conductance,
              conductance_cor_threshold = conductance_cor_threshold
            )
            fit_rows[[model_name]] <- fit_row

            if (!fit_row$fit_ok)
            {
              common_parameters <- intersect(effect_parameters,
                                             spec$parameter_names)
              if (length(common_parameters))
              {
                for (parameter in common_parameters)
                {
                  parameter_i <- parameter_i + 1L
                  parameter_results[[parameter_i]] <-
                    .covariance_power_parameter_row(
                      fit_row = fit_row,
                      parameter = parameter,
                      true = theta_external[[parameter]],
                      estimate = NA_real_,
                      se = NA_real_,
                      alpha = alpha
                    )
                }
              }
              next
            }

            coef_fit <- coef(fit)
            se_fit <- .covariance_power_se(fit)
            common_parameters <- intersect(effect_parameters, names(coef_fit))
            if (length(common_parameters))
            {
              for (parameter in common_parameters)
              {
                parameter_i <- parameter_i + 1L
                parameter_results[[parameter_i]] <-
                  .covariance_power_parameter_row(
                    fit_row = fit_row,
                    parameter = parameter,
                    true = theta_external[[parameter]],
                    estimate = coef_fit[[parameter]],
                    se = se_fit[[parameter]],
                    alpha = alpha
                  )
              }
            }
          }

          fit_table <- do.call(rbind, fit_rows)
          fit_table <- .covariance_power_mark_selection(fit_table)
          for (row in seq_len(nrow(fit_table)))
          {
            result_i <- result_i + 1L
            results[[result_i]] <- fit_table[row, , drop = FALSE]
          }
        }
      }
    }
  }

  results <- if (length(results))
    do.call(rbind, results)
  else
    data.frame()
  rownames(results) <- NULL

  parameter_results <- if (length(parameter_results))
    do.call(rbind, parameter_results)
  else
    data.frame()
  rownames(parameter_results) <- NULL

  out <- list(
    call = match.call(),
    results = results,
    summary = .covariance_power_add_parameter_power(
      .covariance_power_summary(results, conductance_cor_threshold),
      parameter_results
    ),
    parameter_results = parameter_results,
    parameter_summary = .covariance_power_parameter_summary(parameter_results),
    settings = list(
      formula = formula,
      sample_sizes = sample_sizes,
      strategies = strategies,
      tau = tau,
      sigma = sigma,
      nu = nu,
      nu_fit = nu_fit,
      nsim = as.integer(nsim),
      n_designs = as.integer(n_designs),
      theta = theta_external,
      theta_internal = theta_internal,
      theta_scale = theta_scale,
      effect_parameters = effect_parameters,
      alpha = alpha,
      conductance_cor_threshold = conductance_cor_threshold
    )
  )
  class(out) <- "terradish_covariance_power"
  out
}

#' Print and read a power assessment
#'
#' Compact display for the object returned by
#' \code{\link{covariance_response_power}}: the settings the sweep ran under,
#' followed by the scenario-level summary table.
#'
#' @param x An object of class \code{terradish_covariance_power}, from
#'   \code{\link{covariance_response_power}}.
#' @param ... Ignored, present for compatibility with the \code{print} generic.
#'
#' @details
#' \strong{How to read the output.}  The header records what the sweep did:
#' how many simulated data sets per design (\code{nsim}), which sample sizes,
#' and which site-selection strategies.  Judge the numbers below it against
#' that \code{nsim}: with a small \code{nsim} the Monte Carlo error on a rate
#' is substantial, so treat a demonstration run as indicative only.
#'
#' The table beneath is \code{x$summary}, one row per scenario (strategy by
#' sample size by fitted model).  \code{fit_rate} is the proportion of
#' simulations that produced a usable fit; a value well below 1 can reflect
#' weak information, numerical difficulty, boundary fits, or a candidate model
#' that is poorly matched to the scenario. \code{conductance_power} is the
#' proportion exceeding the specified conductance-correlation threshold,
#' \code{mean_conductance_cor} summarizes correlation with the generating
#' conductance surface, and the model-selection columns report how often each
#' candidate had the lowest AIC or AICc among usable fits.
#'
#' Per-coefficient results (power, bias, RMSE, and interval coverage) are not
#' printed, because there is one row per parameter per scenario.  Read them
#' from \code{x$parameter_summary}.  Power there is the proportion of
#' simulations in which the coefficient was both correctly signed and
#' significant, so it is the quantity to compare against a target such as 0.8.
#' Use \code{n_intervals} to interpret \code{coverage_given_interval}.
#'
#' @return \code{x}, invisibly.  Called for the printed output.
#'
#' @seealso \code{\link{covariance_response_power}} for the sweep itself and
#'   what each returned component contains,
#'   \code{\link{simulate_covariance_response}} for a single simulated data
#'   set, and \code{\link{terradish}} for fitting one.  See
#'   \code{vignette("v10-simulation-design", package = "terradish")} for a worked
#'   study-design walkthrough.
#'
#' @family simulation and study design
#'
#' @examples
#' \donttest{
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude), terra::unwrap(melip.forestcover))
#' names(covariates) <- c("altitude", "forestcover")
#' # coarsened, and only a handful of simulations, so the example is quick
#' covariates <- scale_covariates(terra::aggregate(covariates, fact = 3,
#'                                                 na.rm = TRUE))
#' # Keep one site per raster cell (some melip sites share a cell).
#' coords <- terra::unwrap(melip.coords)
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' surface <- conductance_surface(covariates, coords[keep])
#'
#' power <- covariance_response_power(
#'   theta        = c(forestcover = 0.5, altitude = -0.4),
#'   formula      = ~ forestcover + altitude,
#'   data         = surface,
#'   sample_sizes = c(8, 12),
#'   strategies   = "spacefill",
#'   tau = 1, sigma = 0.2, nu = 100,
#'   nsim = 3,          # raise to 200+ for a real power estimate
#'   seed = 1,
#'   control = NewtonRaphsonControl(maxit = 8)
#' )
#'
#' power                     # settings header plus the scenario summary
#' power$parameter_summary   # per-coefficient power, bias, RMSE, coverage
#' }
#'
#' @method print terradish_covariance_power
#' @export
print.terradish_covariance_power <- function(x, ...)
{
  cat("Covariance-response power assessment\n")
  cat("Simulations per design:", x$settings$nsim, "\n")
  cat("Sample sizes:", paste(x$settings$sample_sizes, collapse = ", "), "\n")
  cat("Strategies:", paste(x$settings$strategies, collapse = ", "), "\n\n")
  if (nrow(x$summary))
    print(x$summary, row.names = FALSE)
  invisible(x)
}

.covariance_power_rhs_formula <- function(formula) .terradish_rhs(formula)

.covariance_power_response_formula <- function(formula)
{
  rhs <- .terradish_rhs(formula)
  stats::as.formula(call("~", quote(genetic_cov), rhs[[2L]]), env = environment(rhs))
}

.covariance_power_theta <- function(theta, conductance_model,
                                    theta_scale = c("external", "internal"))
{
  theta_scale <- match.arg(theta_scale)
  default <- attr(.externalize_conductance_model(conductance_model),
                  "default", exact = TRUE)
  if (is.null(default))
    stop("Conductance model does not define default parameters.",
         call. = FALSE)

  theta <- c(theta)
  if (length(theta) != length(default))
    stop("`theta` must have one value per conductance parameter.",
         call. = FALSE)
  if (is.null(names(theta)))
    names(theta) <- names(default)
  if (anyDuplicated(names(theta)))
    stop("`theta` names must be unique.", call. = FALSE)
  missing_names <- setdiff(names(default), names(theta))
  extra_names <- setdiff(names(theta), names(default))
  if (length(missing_names) || length(extra_names))
    stop("`theta` names must match the conductance-model parameters.",
         call. = FALSE)
  theta <- theta[names(default)]

  if (identical(theta_scale, "external"))
  {
    external <- theta
    internal <- .conductance_model_to_internal(theta, conductance_model)
  }
  else
  {
    internal <- theta
    external <- .conductance_model_to_external(theta, conductance_model)
  }
  list(external = external, internal = internal)
}

.covariance_power_model_specs <- function(fit_models, formula,
                                          conductance_model, data)
{
  if (is.null(fit_models))
    fit_models <- list(truth = list(formula = formula,
                                    conductance_model = conductance_model))
  if (!is.list(fit_models) || !length(fit_models))
    stop("`fit_models` must be a non-empty list.", call. = FALSE)
  if (is.null(names(fit_models)) || any(!nzchar(names(fit_models))))
    names(fit_models) <- paste0("model", seq_along(fit_models))

  out <- lapply(seq_along(fit_models), function(i)
  {
    spec <- fit_models[[i]]
    if (inherits(spec, "formula"))
      spec <- list(formula = spec, conductance_model = conductance_model)
    if (!is.list(spec))
      stop("Each `fit_models` entry must be a list or formula.",
           call. = FALSE)
    if (is.null(spec$formula))
      spec$formula <- formula
    if (is.null(spec$conductance_model))
      spec$conductance_model <- conductance_model
    if (!inherits(spec$formula, "formula"))
      stop("Each candidate model `formula` must be a formula.",
           call. = FALSE)
    if (!inherits(spec$conductance_model,
                  c("terradish_conductance_model_factory",
                    "radish_conductance_model_factory")))
      stop("Each candidate `conductance_model` must be a conductance-model factory.",
           call. = FALSE)
    rhs <- .covariance_power_rhs_formula(spec$formula)
    uniform <- !length(attr(terms(rhs), "term.labels"))
    if (uniform) spec$conductance_model <- loglinear_conductance
    .validate_conductance_graph(spec$conductance_model, data)
    model <- spec$conductance_model(rhs, data$x)
    spec$parameter_names <- if (uniform) character() else names(attr(model, "default"))
    spec
  })
  names(out) <- names(fit_models)
  out
}

.covariance_power_spec_value <- function(spec, name, default)
{
  if (!is.null(spec[[name]]))
    spec[[name]]
  else
    default
}

.covariance_power_next_seed <- function()
{
  sample.int(.Machine$integer.max, 1L)
}

.covariance_power_indices <- function(data, n_focal, sample_size, strategy,
                                      seed)
{
  control <- list(n_landmarks = as.integer(sample_size),
                  method = strategy,
                  seed = seed)
  .landmark_indices(data, n_focal, control)
}

.covariance_power_subset_graph <- function(data, index)
  .terradish_subset_graph_focal(data, index)

.covariance_power_se <- function(fit)
{
  theta <- coef(fit)
  out <- rep(NA_real_, length(theta))
  names(out) <- names(theta)
  vcov <- .terradish_conductance_vcov(fit)
  if (is.null(vcov))
    return(out)
  se <- sqrt(diag(vcov))
  names(se) <- names(theta)
  out[names(se)] <- se
  out
}

.covariance_power_result_row <- function(scenario_id, strategy, sample_size,
                                         design, simulation, model, status,
                                         elapsed, n_focal, n_pairs, fit,
                                         true_conductance,
                                         conductance_cor_threshold)
{
  uniform <- identical(fit$convergence$criterion, "no_conductance_parameters")
  ok <- identical(status, "OK") && inherits(fit, c("terradish", "radish")) &&
    (length(coef(fit)) > 0L || uniform) && .terradish_fit_converged(fit)
  if (identical(status, "OK") && inherits(fit, c("terradish", "radish")) &&
      !.terradish_fit_converged(fit))
    status <- "NONCONVERGED: outer or final nuisance optimization failed or lacks diagnostics."
  if (identical(status, "OK") && !ok)
    status <- "UNIDENTIFIED: no estimated conductance coefficients."
  fitted_conductance <- if (ok && !uniform)
    tryCatch(fit$submodels$f(fit$mle$theta)$conductance,
             error = function(e) rep(NA_real_, length(true_conductance)))
  else
    rep(NA_real_, length(true_conductance))

  # When the fit fails for every replicate in a cell, fitted_conductance is
  # all NA and stats::cor(use = "complete.obs") raises "no complete element
  # pairs". tryCatch demotes that to NA so a failed cell still produces a
  # complete result row instead of aborting the entire scenario.
  safe_cor <- function(x, y, method = "pearson") {
    tryCatch(
      suppressWarnings(stats::cor(x, y, use = "complete.obs",
                                  method = method)),
      error = function(e) NA_real_
    )
  }
  conductance_cor      <- safe_cor(true_conductance, fitted_conductance)
  conductance_spearman <- safe_cor(true_conductance, fitted_conductance,
                                   method = "spearman")
  # A uniform generating surface has no spatial pattern to recover, so its
  # rows are unavailable rather than failures.
  constant_truth <- isTRUE(stats::sd(true_conductance, na.rm = TRUE) == 0)

  aicc <- if (ok && n_focal > fit$df + 1)
    -2 * fit$loglik + 2 * fit$df * (n_focal / (n_focal - fit$df - 1))
  else
    NA_real_

  data.frame(
    scenario_id = scenario_id,
    strategy = strategy,
    sample_size = as.integer(sample_size),
    design = as.integer(design),
    simulation = as.integer(simulation),
    model = model,
    n_focal = as.integer(n_focal),
    n_pairs = as.numeric(n_pairs),
    status = status,
    fit_ok = ok,
    likelihood_eligible = ok && isTRUE(is.finite(fit$aic)),
    surface_recovery_available = ok && !uniform && !constant_truth &&
      is.finite(conductance_cor),
    elapsed = elapsed,
    loglik = if (ok) fit$loglik else NA_real_,
    df = if (ok) fit$df else NA_real_,
    AIC = if (ok) fit$aic else NA_real_,
    AICc = aicc,
    Delta_AIC = NA_real_,
    Delta_AICc = NA_real_,
    selected_AIC = FALSE,
    selected_AICc = FALSE,
    selection_complete = NA,
    conductance_cor = conductance_cor,
    conductance_spearman = conductance_spearman,
    conductance_recovered = if (uniform || constant_truth) NA else
      isTRUE(is.finite(conductance_cor) && conductance_cor >= conductance_cor_threshold),
    stringsAsFactors = FALSE
  )
}

.covariance_power_mark_selection <- function(x)
{
  for (criterion in c("AIC", "AICc"))
  {
    value <- x[[criterion]]
    ok <- is.finite(value)
    if (any(ok))
    {
      x[[paste0("Delta_", criterion)]][ok] <- value[ok] - min(value[ok])
      x[[paste0("selected_", criterion)]][ok] <- value[ok] == min(value[ok])
    }
  }
  # Selection ranks the eligible candidates. Record whether every candidate
  # was eligible, so a win over a failed competitor can be told apart.
  x$selection_complete <- all(is.finite(x$AIC))
  x
}

.covariance_power_parameter_row <- function(fit_row, parameter, true,
                                            estimate, se, alpha)
{
  zcrit <- stats::qnorm(1 - alpha / 2)
  lower <- estimate - zcrit * se
  upper <- estimate + zcrit * se
  p_value <- if (is.finite(estimate) && is.finite(se) && se > 0)
    2 * stats::pnorm(-abs(estimate / se))
  else
    NA_real_
  significant <- is.finite(p_value) && p_value < alpha
  correct_sign <- is.finite(estimate) && sign(estimate) == sign(true)
  recovered <- isTRUE(significant && correct_sign)
  interval_available <- is.finite(se) && se > 0 &&
    is.finite(lower) && is.finite(upper)
  covers_true <- interval_available && lower <= true && true <= upper

  data.frame(
    scenario_id = fit_row$scenario_id,
    strategy = fit_row$strategy,
    sample_size = fit_row$sample_size,
    design = fit_row$design,
    simulation = fit_row$simulation,
    model = fit_row$model,
    parameter = parameter,
    status = fit_row$status,
    fit_ok = fit_row$fit_ok,
    true = true,
    estimate = estimate,
    se = se,
    lower = lower,
    upper = upper,
    p_value = p_value,
    significant = significant,
    correct_sign = correct_sign,
    recovered = recovered,
    interval_available = interval_available,
    covers_true = covers_true,
    stringsAsFactors = FALSE
  )
}

.covariance_power_summary <- function(results, conductance_cor_threshold)
{
  if (!nrow(results))
    return(data.frame())
  groups <- split(results,
                  interaction(results$strategy, results$sample_size,
                              results$model, drop = TRUE))
  out <- lapply(groups, function(x)
  {
    data.frame(
      strategy = x$strategy[[1]],
      sample_size = x$sample_size[[1]],
      model = x$model[[1]],
      n_replicates = nrow(x),
      fit_rate = mean(x$fit_ok),
      n_likelihood_eligible = sum(x$likelihood_eligible),
      n_surface_recovery_available = sum(x$surface_recovery_available),
      conductance_power = .covariance_power_mean(x$conductance_recovered),
      mean_conductance_cor = .covariance_power_mean(x$conductance_cor),
      mean_conductance_spearman = .covariance_power_mean(
        x$conductance_spearman),
      n_selection_complete = sum(x$selection_complete, na.rm = TRUE),
      selected_AIC_rate = mean(x$selected_AIC),
      selected_AICc_rate = mean(x$selected_AICc),
      mean_elapsed = .covariance_power_mean(x$elapsed),
      conductance_cor_threshold = conductance_cor_threshold,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out[order(out$sample_size, out$strategy, out$model), , drop = FALSE]
}

.covariance_power_add_parameter_power <- function(summary, parameter_results)
{
  summary$all_parameter_power <- NA_real_
  if (!nrow(summary) || !nrow(parameter_results))
    return(summary)

  replicate_groups <- split(
    parameter_results,
    interaction(parameter_results$strategy,
                parameter_results$sample_size,
                parameter_results$model,
                parameter_results$design,
                parameter_results$simulation,
                drop = TRUE)
  )
  replicate_power <- do.call(rbind, lapply(replicate_groups, function(x)
  {
    data.frame(
      strategy = x$strategy[[1]],
      sample_size = x$sample_size[[1]],
      model = x$model[[1]],
      all_recovered = all(x$recovered),
      stringsAsFactors = FALSE
    )
  }))

  scenario_groups <- split(
    replicate_power,
    interaction(replicate_power$strategy,
                replicate_power$sample_size,
                replicate_power$model,
                drop = TRUE)
  )
  scenario_power <- do.call(rbind, lapply(scenario_groups, function(x)
  {
    data.frame(
      strategy = x$strategy[[1]],
      sample_size = x$sample_size[[1]],
      model = x$model[[1]],
      all_parameter_power = mean(x$all_recovered),
      stringsAsFactors = FALSE
    )
  }))

  key_summary <- paste(summary$strategy, summary$sample_size, summary$model,
                       sep = "\r")
  key_power <- paste(scenario_power$strategy, scenario_power$sample_size,
                     scenario_power$model, sep = "\r")
  idx <- match(key_summary, key_power)
  has_match <- !is.na(idx)
  summary$all_parameter_power[has_match] <-
    scenario_power$all_parameter_power[idx[has_match]]
  summary
}

.covariance_power_parameter_summary <- function(parameter_results)
{
  if (!nrow(parameter_results))
    return(data.frame())
  groups <- split(parameter_results,
                  interaction(parameter_results$strategy,
                              parameter_results$sample_size,
                              parameter_results$model,
                              parameter_results$parameter,
                              drop = TRUE))
  out <- lapply(groups, function(x)
  {
    fit_ok <- x$fit_ok
    estimate <- x$estimate
    true <- x$true[[1]]
    data.frame(
      strategy = x$strategy[[1]],
      sample_size = x$sample_size[[1]],
      model = x$model[[1]],
      parameter = x$parameter[[1]],
      true = true,
      n_replicates = nrow(x),
      fit_rate = mean(fit_ok),
      power = mean(x$recovered),
      correct_sign_rate = mean(x$correct_sign),
      significant_rate = mean(x$significant),
      coverage = mean(x$covers_true),
      n_intervals = sum(x$interval_available),
      coverage_given_interval = .covariance_power_mean(
        x$covers_true[x$interval_available]),
      mean_estimate = .covariance_power_mean(estimate),
      bias = .covariance_power_mean(estimate - true),
      rmse = sqrt(.covariance_power_mean((estimate - true)^2)),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out[order(out$sample_size, out$strategy, out$model, out$parameter),
      , drop = FALSE]
}

.covariance_power_mean <- function(x)
{
  if (!any(is.finite(x)))
    return(NA_real_)
  mean(x[is.finite(x)])
}
