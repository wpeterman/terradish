setRefClass("FunctionCall", fields = list(count = "integer"))

.terradish_new_diagnostics <- function()
{
  diagnostics <- new.env(parent = emptyenv())
  for (name in c("algorithm_calls",
                 "objective_evaluations",
                 "gradient_evaluations",
                 "hessian_evaluations",
                 "partial_evaluations",
                 "line_search_trials",
                 "line_search_objective_only_trials",
                 "line_search_gradient_trials",
                 "solver_setups",
                 "solver_solves"))
    diagnostics[[name]] <- 0L
  diagnostics$solver_setup_time <- 0
  diagnostics$solver_solve_time <- 0
  diagnostics
}

.terradish_increment_diagnostic <- function(diagnostics, name, value = 1L)
{
  if (is.null(diagnostics) || !is.environment(diagnostics))
    return(invisible(NULL))
  current <- diagnostics[[name]]
  if (is.null(current))
    current <- if (is.integer(value)) 0L else 0
  diagnostics[[name]] <- current + value
  invisible(diagnostics[[name]])
}

.terradish_record_line_search_trial <- function(control,
                                                objective_only = FALSE,
                                                gradient = FALSE)
{
  diagnostics <- control$diagnostics
  .terradish_increment_diagnostic(diagnostics, "line_search_trials")
  if (isTRUE(objective_only))
    .terradish_increment_diagnostic(diagnostics, "line_search_objective_only_trials")
  if (isTRUE(gradient))
    .terradish_increment_diagnostic(diagnostics, "line_search_gradient_trials")
  invisible(NULL)
}

.terradish_record_algorithm_diagnostics <- function(diagnostics,
                                                    fit,
                                                    objective = TRUE,
                                                    gradient = TRUE,
                                                    hessian = TRUE,
                                                    partial = FALSE)
{
  .terradish_increment_diagnostic(diagnostics, "algorithm_calls")
  if (isTRUE(objective))
    .terradish_increment_diagnostic(diagnostics, "objective_evaluations")
  if (isTRUE(gradient))
    .terradish_increment_diagnostic(diagnostics, "gradient_evaluations")
  if (isTRUE(hessian))
    .terradish_increment_diagnostic(diagnostics, "hessian_evaluations")
  if (isTRUE(partial))
    .terradish_increment_diagnostic(diagnostics, "partial_evaluations")

  solver_diagnostics <- fit$algorithm_diagnostics
  if (is.null(solver_diagnostics))
    return(invisible(NULL))

  .terradish_increment_diagnostic(diagnostics, "solver_setups",
                                  solver_diagnostics$solver_setups)
  .terradish_increment_diagnostic(diagnostics, "solver_solves",
                                  solver_diagnostics$solver_solves)
  .terradish_increment_diagnostic(diagnostics, "solver_setup_time",
                                  solver_diagnostics$solver_setup_time)
  .terradish_increment_diagnostic(diagnostics, "solver_solve_time",
                                  solver_diagnostics$solver_solve_time)
  invisible(NULL)
}

.terradish_diagnostics_snapshot <- function(diagnostics)
{
  if (is.null(diagnostics) || !is.environment(diagnostics))
    return(NULL)

  names <- c("algorithm_calls",
             "objective_evaluations",
             "gradient_evaluations",
             "hessian_evaluations",
             "partial_evaluations",
             "line_search_trials",
             "line_search_objective_only_trials",
             "line_search_gradient_trials",
             "solver_setups",
             "solver_solves",
             "solver_setup_time",
             "solver_solve_time")
  out <- lapply(names, function(name) diagnostics[[name]])
  names(out) <- names
  out
}

.safe_hessian_inverse <- function(x)
{
  tryCatch(solve(x), error = function(e) ginv(x))
}

.conditional_phi_table <- function(phi, phi_hessian, conf.level = 0.95, omit = character())
{
  if (is.null(phi)) return(NULL)
  .confidence_level(conf.level, "conf.level")
  phi <- c(phi)
  if (is.null(names(phi))) names(phi) <- as.character(seq_along(phi))
  vcov <- .information_covariance(phi_hessian, names(phi), omit = omit)
  se <- sqrt(diag(vcov))
  z <- qnorm((1 + conf.level) / 2)
  pct <- format(100 * conf.level, trim = TRUE, scientific = FALSE)

  table <- cbind("Estimate" = phi,
                 "Std. Error" = se,
                 phi - z * se,
                 phi + z * se)
  colnames(table) <- c("Estimate", "Std. Error",
                       paste0("Lower ", pct, "%"),
                       paste0("Upper ", pct, "%"))
  rownames(table) <- names(phi)

  list(table = table, vcov = vcov, status = attr(vcov, "status", exact = TRUE))
}

.terradish_amg_control_defaults <- function()
{
  list(
    adaptive = TRUE,
    tol_early = 1e-4,
    tol_mid = 1e-6,
    tol_final = 1e-8,
    maxit_early = 100L,
    maxit_mid = 250L,
    maxit_final = 400L,
    warmup_evals = 3L
  )
}

.terradish_solver_control_for_phase <- function(solver, solver_control = NULL, eval_count = 0L, final = FALSE)
{
  if (!solver %in% c("amg", "auto"))
    return(solver_control)

  control <- if (is.null(solver_control)) list() else as.list(solver_control)
  defaults <- .terradish_amg_control_defaults()
  control <- modifyList(defaults, control)

  if (!isTRUE(control$adaptive))
  {
    if (is.null(control$tol) && !is.null(control$tol_final))
      control$tol <- control$tol_final
    if (is.null(control$maxit) && !is.null(control$maxit_final))
      control$maxit <- control$maxit_final
    return(control)
  }

  phase <- if (isTRUE(final))
    "final"
  else if (as.integer(eval_count) <= as.integer(control$warmup_evals))
    "early"
  else
    "mid"

  control$tol <- switch(
    phase,
    early = control$tol_early,
    mid = control$tol_mid,
    final = control$tol_final
  )
  control$maxit <- switch(
    phase,
    early = as.integer(control$maxit_early),
    mid = as.integer(control$maxit_mid),
    final = as.integer(control$maxit_final)
  )
  control$adaptive_phase <- phase
  control
}

.terradish_landmark_control_defaults <- function()
{
  list(
    n_landmarks = NULL,
    fraction = 0.5,
    min_landmarks = 8L,
    max_landmarks = 64L,
    method = "spacefill",
    seed = NULL,
    exact_refine = TRUE
  )
}

.normalize_landmark_control <- function(control, n_focal)
{
  control <- if (is.null(control)) list() else as.list(control)
  defaults <- .terradish_landmark_control_defaults()
  control <- modifyList(defaults, control)
  if (!isTRUE(control$exact_refine))
    stop("Unrefined approximations are not supported in the terradish core; available on the experimental branch.",
         call. = FALSE)

  requested <- control$n_landmarks
  if (is.null(requested))
  {
    requested <- ceiling(n_focal * control$fraction)
    requested <- max(as.integer(control$min_landmarks), as.integer(requested))
    requested <- min(as.integer(control$max_landmarks), requested)
  }

  requested <- min(as.integer(control$max_landmarks), requested, as.integer(n_focal))
  control$n_landmarks <- as.integer(requested)
  control$method <- match.arg(control$method, c("spacefill", "random", "sequential"))
  control
}

.deme_coordinates <- function(data)
{
  coords <- data$vertex_coordinates
  if (is.null(coords) || is.null(data$demes))
    return(NULL)
  coords <- as.matrix(coords)
  if (nrow(coords) < max(data$demes))
    return(NULL)
  coords[data$demes, , drop = FALSE]
}

.spacefill_landmarks <- function(coords, k)
{
  n <- nrow(coords)
  if (k >= n)
    return(seq_len(n))

  center <- colMeans(coords, na.rm = TRUE)
  d_center <- rowSums(sweep(coords, 2, center, FUN = "-")^2)
  picked <- integer(k)
  picked[1] <- which.min(d_center)

  min_dist <- rowSums(sweep(coords, 2, coords[picked[1], ], FUN = "-")^2)
  min_dist[picked[1]] <- -Inf

  for (i in 2:k)
  {
    picked[i] <- which.max(min_dist)
    d_new <- rowSums(sweep(coords, 2, coords[picked[i], ], FUN = "-")^2)
    min_dist <- pmin(min_dist, d_new)
    min_dist[picked[seq_len(i)]] <- -Inf
  }

  sort(unique(as.integer(picked)))
}

.landmark_indices <- function(data, n_focal, control)
{
  if (control$n_landmarks >= n_focal)
    return(seq_len(n_focal))

  if (!is.null(control$seed))
    set.seed(control$seed)

  idx <- switch(
    control$method,
    random = sort(sample.int(n_focal, control$n_landmarks)),
    sequential = unique(as.integer(round(seq(1, n_focal, length.out = control$n_landmarks)))),
    spacefill = {
      coords <- .deme_coordinates(data)
      if (is.null(coords))
        sort(sample.int(n_focal, control$n_landmarks))
      else
        .spacefill_landmarks(coords, control$n_landmarks)
    }
  )

  if (length(idx) < control$n_landmarks)
  {
    missing <- setdiff(seq_len(n_focal), idx)
    idx <- sort(c(idx, missing[seq_len(control$n_landmarks - length(idx))]))
  }

  idx
}

.terradish_landmark_subset <- function(data, S, approximation_control = NULL)
{
  n_focal <- nrow(S)
  control <- .normalize_landmark_control(approximation_control, n_focal)
  idx <- .landmark_indices(data, n_focal, control)

  subset_data <- .terradish_subset_graph_focal(data, idx)

  list(
    data = subset_data,
    S = S[idx, idx, drop = FALSE],
    index = idx,
    control = control,
    used = length(idx) < n_focal
  )
}

.conductance_model_bounds <- function(conductance_model)
{
  default <- attr(conductance_model, "default", exact = TRUE)
  if (is.null(default))
    stop("Conductance model does not define default parameters", call. = FALSE)

  lower <- attr(conductance_model, "lower", exact = TRUE)
  upper <- attr(conductance_model, "upper", exact = TRUE)

  if (is.null(lower))
    lower <- rep(-Inf, length(default))
  if (is.null(upper))
    upper <- rep(Inf, length(default))

  lower <- c(lower)
  upper <- c(upper)
  if (length(lower) != length(default) || length(upper) != length(default))
    stop("Conductance-model bounds must have the same length as the default parameter vector",
         call. = FALSE)

  names(lower) <- names(default)
  names(upper) <- names(default)
  list(lower = lower, upper = upper)
}

.conductance_model_parameter_scale <- function(conductance_model)
{
  default <- attr(conductance_model, "default", exact = TRUE)
  if (is.null(default))
    stop("Conductance model does not define default parameters", call. = FALSE)

  scale <- attr(conductance_model, "parameter_scale", exact = TRUE)
  if (is.null(scale))
    scale <- rep(1, length(default))

  scale <- c(scale)
  if (length(scale) != length(default))
    stop("Conductance-model parameter scales must match the parameter vector length",
         call. = FALSE)
  names(scale) <- names(default)
  scale
}

.conductance_model_to_internal <- function(theta, conductance_model)
{
  theta <- c(theta)
  scale <- .conductance_model_parameter_scale(conductance_model)
  names(theta) <- names(scale)
  theta / scale
}

.conductance_model_to_external <- function(theta, conductance_model)
{
  theta <- c(theta)
  scale <- .conductance_model_parameter_scale(conductance_model)
  names(theta) <- names(scale)
  theta * scale
}

.conductance_model_gradient_to_external <- function(gradient, conductance_model)
{
  gradient <- c(gradient)
  scale <- .conductance_model_parameter_scale(conductance_model)
  names(gradient) <- names(scale)
  gradient / scale
}

.conductance_model_hessian_to_external <- function(hessian, conductance_model)
{
  scale <- .conductance_model_parameter_scale(conductance_model)
  sweep(sweep(hessian, 1, scale, "/"), 2, scale, "/")
}

.conductance_model_vcov_to_internal <- function(vcov, conductance_model)
{
  scale <- .conductance_model_parameter_scale(conductance_model)
  sweep(sweep(vcov, 1, scale, "/"), 2, scale, "/")
}

.externalize_conductance_model <- function(conductance_model)
{
  parameter_scale <- .conductance_model_parameter_scale(conductance_model)

  external_model <- function(theta)
  {
    theta_internal <- c(theta) / parameter_scale
    names(theta_internal) <- names(parameter_scale)
    out <- conductance_model(theta_internal)

    out$df__dtheta <- function(k)
      conductance_model(theta_internal)$df__dtheta(k) / parameter_scale[k]
    out$df__dtheta_matrix <- sweep(out$df__dtheta_matrix, 2, parameter_scale, "/")
    out$d2f__dtheta_dtheta <- function(k, l)
      conductance_model(theta_internal)$d2f__dtheta_dtheta(k, l) /
      (parameter_scale[k] * parameter_scale[l])

    confint_internal <- out$confint
    out$confint <- function(theta, vcov, quantile = 0.95,
                            scale = c("conductance", "linpred"))
    {
      scale_arg <- match.arg(scale)
      theta_internal_local <- c(theta) / parameter_scale
      names(theta_internal_local) <- names(parameter_scale)
      vcov_internal <- .conductance_model_vcov_to_internal(vcov, conductance_model)
      confint_internal(theta_internal_local, vcov_internal,
                       quantile = quantile, scale = scale_arg)
    }

    out
  }

  class(external_model) <- class(conductance_model)
  attrs <- attributes(conductance_model)
  if (!is.null(attr(conductance_model, "default", exact = TRUE)))
    attrs$default <- .conductance_model_to_external(attr(conductance_model, "default", exact = TRUE),
                                                    conductance_model)
  if (!is.null(attr(conductance_model, "lower", exact = TRUE)))
    attrs$lower <- .conductance_model_to_external(attr(conductance_model, "lower", exact = TRUE),
                                                  conductance_model)
  if (!is.null(attr(conductance_model, "upper", exact = TRUE)))
    attrs$upper <- .conductance_model_to_external(attr(conductance_model, "upper", exact = TRUE),
                                                  conductance_model)
  for (nm in names(attrs))
    attr(external_model, nm) <- attrs[[nm]]

  info <- attr(external_model, "gaussian_scale_info", exact = TRUE)
  if (!is.null(info))
    attr(external_model, "gaussian_scale_info") <- info

  external_model
}

.run_terradish_optimizer <- function(theta, optfn, optimizer, control,
                                     lower = rep(-Inf, length(theta)),
                                     upper = rep(Inf, length(theta)))
{
  if (optimizer == "newton")
    return(BoxConstrainedNewton(theta, optfn,
                                lower = lower,
                                upper = upper,
                                control = control))
  BoxConstrainedBFGS(theta, optfn,
                     lower = lower,
                     upper = upper,
                     control = control)
}

.conductance_model_factory_attr <- function(model, attr_name, default = NULL)
{
  out <- attr(model, attr_name, exact = TRUE)
  if (is.null(out))
    default
  else
    out
}

.resolve_terradish_optimizer <- function(optimizer, n_theta,
                                         conductance_model_factory = NULL)
{
  preferred <- .conductance_model_factory_attr(conductance_model_factory,
                                               "preferred_optimizer")
  if (identical(optimizer, "auto") && !is.null(preferred))
    return(preferred)
  if (identical(optimizer, "auto") && as.integer(n_theta) > 3L)
    return("bfgs")
  if (identical(optimizer, "auto"))
    return("newton")
  optimizer
}

#' Fit a conductance model by maximum likelihood
#'
#' Uses maximum likelihood to fit a parameterized conductance surface to genetic data,
#' given a function relating spatial data to conductance (a "conductance model")
#' and a function linking the graph kernel to an observed genetic distance or
#' covariance matrix (a "measurement model").
#'
#' @param formula A formula with a genetic response on the left and raster
#'   predictors on the right. The response can be a square numeric matrix,
#'   a numeric Matrix object, or a \code{dist} object on the chosen
#'   measurement scale. Site labels, when supplied, must agree in order
#'   across the response, graph, and labeled environmental covariates.
#'   The response is read where the formula was created, as in
#'   \code{model.frame()}, and otherwise where \code{terradish()} is called.
#'   If both places define it with different values, the fit stops. Right-side
#'   variables must be raster layers of \code{data}; other objects in the
#'   formula environment may supply only constants, such as spline settings.
#' @param data An object of class \code{terradish_graph} (see
#'   \code{\link{conductance_surface}})
#' @param conductance_model A function of class
#'   \code{terradish_conductance_model_factory} (see
#'   \code{\link{terradish_conductance_model_factory}})
#' @param measurement_model A function of class
#'   \code{terradish_measurement_model} (see
#'   \code{\link{terradish_measurement_model}})
#' @param nu Effective Wishart degrees of freedom passed to measurement models
#'   that require it, such as \code{\link{generalized_wishart}} and
#'   \code{\link{wishart_covariance}}. It must be supplied and is not estimated.
#'   It sets effective information; the marker count is a common working
#'   choice but not a validated effective value. Report sensitivity
#'   across plausible values with \code{\link{terradish_rescale_nu}}.
#'   Ignored by non-Wishart measurement models.
#' @param theta Optional starting values for the conductance parameters, on
#'   the scale reported by \code{coef()} (log conductance per unit of each
#'   covariate and map units for Gaussian \code{sigma.<layer>} terms). Names
#'   determine the order when supplied. The default \code{NULL} uses the conductance
#'   model's default start, which is zero for every log-linear coefficient.
#' @param leverage Logical. Compute leverage (influence) arrays? When
#'   \code{TRUE}, the fit stores \code{leverage$S}, a focal-site by focal-site
#'   by parameter array giving the first-order change in each conductance
#'   estimate per unit change in each entry of the response matrix, and
#'   \code{leverage$X}, the corresponding array for the spatial covariates
#'   (the change in each estimate per unit change in a design column at a
#'   graph vertex). Dummy and spline columns use the fitted design scale.
#'   Large absolute values flag observations or cells that drive an estimate.
#'   Leverage is unavailable for Gaussian scale-aware models and for fits
#'   without conductance coefficients, and \code{leverage$status} gives the
#'   reason when either array is absent.
#' @param nonnegative Force regression-like \code{measurement_model} to have nonnegative slope?
#' @param conductance Retained for backward compatibility. Only
#'   \code{conductance = TRUE} is currently implemented.
#' @param optimizer The optimization algorithm to use: \code{newton} uses the
#'   exact Hessian during optimization, with computational cost that grows
#'   linearly with the number of parameters; \code{bfgs} uses an approximate
#'   Hessian during optimization with cheaper iterations but often more steps;
#'   and \code{auto} selects \code{bfgs} when there are more than three
#'   conductance parameters and \code{newton} otherwise, unless the
#'   conductance model declares a preferred optimizer (the Gaussian
#'   scale-aware model always prefers \code{bfgs}). Regardless of the
#'   optimizer, \code{terradish()} evaluates the fitted model once more at the
#'   final parameter values using the requested \code{curvature}, so standard
#'   errors and summaries use the selected final derivative machinery.
#' @param verbose Logical.  Should the optimizer report its progress?  The
#'   default \code{FALSE} fits silently.  Set \code{TRUE} to see the iteration
#'   count, objective value, gradient norm, and Hessian determinant at each
#'   step, which is what you want when a fit fails to converge or you are
#'   tuning \code{control}.  The trace is emitted with \code{message()}, so you
#'   can also capture or silence it with \code{suppressMessages()}.  Setting
#'   \code{verbose} explicitly overrides the \code{verbose} field of
#'   \code{control}; leaving it alone lets a hand-built \code{control} object
#'   speak for itself.  The much noisier line-search trace stays separate: turn
#'   it on with
#'   \code{control = NewtonRaphsonControl(ls.control = HagerZhangControl(verbose = TRUE))}.
#' @param control A list containing options for the optimization routine (see \code{\link{NewtonRaphsonControl}} for list)
#' @param validate Deprecated and ignored. Numerical validation of leverage
#'   is not implemented in \code{terradish()}. Any value other than
#'   \code{FALSE} gives a deprecation warning and the fit proceeds unchanged.
#'   The argument will be removed in a future release.
#' @param cores Number of worker processes. \code{1} evaluates serially.
#'   Parallel execution is experimental and uses PSOCK workers on every
#'   operating system. Only Hessian and partial solves run in parallel; AMG
#'   and cached CHOLMOD ignore this setting. Multiple workers can be slower
#'   on small graphs. A one-time message explains these limits when applicable.
#'   On Windows, one PSOCK cluster is retained for the duration of the fit
#'   instead of being rebuilt for every derivative evaluation.
#' @param measurement_control Optional \code{\link{NewtonRaphsonControl}} object
#'   for the inner nuisance-parameter profile. This is separate from
#'   \code{control}, which governs optimization of the conductance parameters.
#'   The fitted object records the inner optimizer's convergence code and
#'   iteration count for the final evaluation.
#'   A failed nuisance warm start is retried from the model's default start,
#'   retaining any fixed values and custom bounds. Warnings from the failed
#'   attempt remain visible; the retry is accepted only if it converges.
#'   Standard MLPE nuisance fits scale the resistance slope internally;
#'   their convergence criterion is therefore independent of resistance units.
#' @param slim Logical. If \code{TRUE}, apply \code{\link{slim_terradish}} to
#'   the returned fit, removing model closures and leverage arrays. Use this for
#'   durable storage only when later conductance prediction and model
#'   reevaluation are unnecessary.
#' @param starts Optional named list of starting points, each \code{NULL}
#'   (the model's default start) or a numeric vector on the scale of
#'   \code{theta}; \code{\link{terradish_start_sets}} builds one. The model is
#'   fitted once from each start with every other argument unchanged. The
#'   returned fit is the converged start (both optimizations at code 0) with
#'   the highest log likelihood; if none converged, it is the start with the
#'   highest log likelihood, with a warning. A start that stops with an error
#'   is recorded and skipped. Warnings from every start are shown. Cannot be
#'   combined with \code{theta}. The default \code{NULL} fits from one start.
#' @param curvature Curvature used for optimization steps and for the returned
#'   covariance matrix. \code{"exact"} (default) uses the exact Hessian.
#'   \code{"gauss_newton"} uses an information-based approximation that drops
#'   residual-weighted second-derivative terms and requires only first
#'   derivatives of the conductance model. It equals the exact Hessian only when
#'   those omitted terms are zero or negligible; convergence alone does not
#'   guarantee agreement. For \code{\link{mlpe}} the two can differ
#'   materially: in the package's tests on the \code{melip} data,
#'   Gauss-Newton standard errors differed from the exact ones by 3 to 14
#'   percent in three configurations and by about a factor of two in a
#'   fourth, so report \code{"exact"} standard errors for MLPE fits.
#'   Standard errors from \code{summary()} are then the asymptotic
#'   information-based errors. With \code{leverage = TRUE} the leverage
#'   diagnostics inherit the same approximation.
#' @param solver Linear-system solver. \code{"direct"} uses sparse Cholesky,
#'   \code{"amg"} uses algebraic multigrid, and \code{"auto"} chooses AMG
#'   above the large-graph threshold regardless of the number of right-hand
#'   sides. AMG iteration counts can rise with conductance contrast.
#' @param solver_control Optional named list of solver settings passed to
#'   \code{\link{terradish_algorithm}}. For \code{solver = "direct"}, supported
#'   entries include \code{factorization}, \code{supernodal_min_vertices},
#'   \code{supernodal_max_rhs}, \code{perm}, and \code{solve_backend}; the
#'   latter can be \code{"matrix"} or the experimental \code{"cholmod_cpp"} and
#'   \code{"cholmod_cpp_cached"} backends.
#'   \code{reference = "auto"} grounds a maximum-conductance vertex on
#'   high-contrast graphs; \code{"last"} retains the original reference.
#'   This changes the numerical solve while preserving the same graph model.
#'   Direct solves also reject relative system residuals exceeding
#'   \code{residual_tolerance = 1e-8}; see \code{\link{terradish_algorithm}}.
#'   For \code{solver = "auto"}, supported selection entries include
#'   \code{auto_direct_max_vertices},
#'   \code{auto_amg_min_vertices}. The legacy \code{auto_direct_max_rhs}
#'   setting is accepted but no longer affects selection. For
#'   \code{solver = "amg"} or \code{"auto"}, \code{terradish()} also
#'   understands an adaptive schedule with entries such as \code{adaptive},
#'   \code{tol_early}, \code{tol_mid}, \code{tol_final}, \code{maxit_early},
#'   \code{maxit_mid}, \code{maxit_final}, and \code{warmup_evals}. AMG controls
#'   also support \code{reuse_preconditioner} to reuse multigrid hierarchy
#'   information across nearby optimization steps when possible, and
#'   \code{reuse_preconditioner_max_age} to periodically rebuild a reused
#'   hierarchy. Direct supernodal factorizations can benefit from a threaded
#'   BLAS, but those thread counts are controlled by the external R/BLAS build
#'   rather than by \code{terradish()} itself.
#'   If a fit stops with a CHOLMOD or non-positive-definite reduced Laplacian
#'   message, the current conductance values made the graph numerically
#'   singular. Common fixes are to scale raster covariates, start conductance
#'   parameters closer to zero, check retained raster cells for missing or
#'   infinite values, and retry with \code{solver = "auto"} or
#'   \code{solver = "amg"} while diagnosing the problem.
#' @param approximation Exploratory approximation used during optimization.
#'   \code{"none"} uses the full focal set throughout. \code{"landmark"}
#'   optimizes first on a space-filling subset of focal populations and then
#'   refines on the full likelihood when supported by the measurement model.
#'   \code{"coarse_raster"} optimizes first on an aggregated raster and then
#'   refines on the full-resolution graph. If multiple coarse
#'   factors are supplied, they are evaluated from coarsest to finest before the
#'   final full-resolution stage. This is an opt-in warm-start strategy, not a
#'   replacement for the exact full-resolution likelihood. Exact refinement
#'   is required.
#' @param approximation_control Optional named list controlling the landmark or
#'   coarse-raster approximation. Landmark entries include
#'   \code{n_landmarks}, \code{fraction}, \code{min_landmarks},
#'   \code{max_landmarks}, \code{method} (\code{"spacefill"},
#'   \code{"random"}, or \code{"sequential"}), \code{seed}, and
#'   \code{exact_refine}. For \code{approximation = "coarse_raster"},
#'   supported entries include \code{factor}, \code{aggregate_fun},
#'   \code{directions}, \code{exact_refine}, and \code{refine_control}; this
#'   path requires \code{conductance_surface(..., saveStack = TRUE)}.
#'   \code{factor} may be a
#'   single positive integer or a vector such as \code{c(8, 4, 2)} for a
#'   multilevel coarse-to-fine warm start. The final reported fit is still
#'   evaluated on the full data. \code{refine_control} may be a
#'   \code{\link{NewtonRaphsonControl}} list used only for that final exact
#'   full-resolution refinement; by default the main \code{control} is reused.
#'   For
#'   \code{measurement_model = leastsquares}, landmark exact-refinement is
#'   guarded and the approximation stage is skipped.
#'
#' @details 
#' \if{html}{\figure{terradish-sticker.png}{options: style='float: right; width: 150px; margin-left: 12px;' alt='terradish logo'}}
#' \if{latex}{\figure{terradish-sticker.png}{options: width=1.5in}}
#' A parameterized conductance surface maps raster covariates to positive vertex
#' conductance. Vertex values define weighted edges and a graph Laplacian
#' \eqn{L(\theta)}. Its generalized inverse \eqn{E(\theta) = L(\theta)^+} is the
#' shared graph-process kernel. Distance likelihoods use resistance distances
#' derived from \eqn{E(\theta)}, whereas covariance likelihoods use the kernel
#' directly. The selected probability model is called the measurement model.
#' These alternatives describe how related genetic summaries are observed; they
#' are not competing biological process theories.
#'
#'
#' For example, a log-linear choice of conductance model is:
#'
#'   \code{vertex_conductance[i] = exp(covariates[i,] \%*\% theta)}
#'
#' where \code{theta} are unknown parameters, \code{covariates} is a design
#' matrix with each row representing a vertex in the graph (cell in the
#' raster). The conductance of a given edge (an off-diagonal entry in the
#' graph Laplacian) is:
#'
#'   \code{edge_conductance[i,j] = vertex_conductance[i] + vertex_conductance[j]}
#'
#' if argument \code{conductance = TRUE}, and
#'
#'   \code{edge_conductance[i,j] = 1/(1/vertex_conductance[i] + 1/vertex_conductance[j])}
#'
#' otherwise. This alternative parameterization is not currently implemented,
#' so \code{conductance} must be \code{TRUE}. This differs by a factor of two
#' from CIRCUITSCAPE, where the edge 
#' conductance/resistance is the average of the vertex conductance/resistance.
#'
#' \code{terradish} estimates \code{theta} by maximizing the selected
#' measurement likelihood for the observed response. The optimization is
#' done via Newton's method (default; requires computation of Hessian during
#' optimization), via the BFGS algorithm (requires gradient only during
#' optimization) if \code{optimizer = "bfgs"}, or via a simple parameter-count
#' heuristic if \code{optimizer = "auto"}. Fitting one parameterized surface
#' to the genetic data, instead of regressing on separately computed
#' resistance distances, follows Peterman and Pope (2021). In all cases, the
#' final returned fit is evaluated at the optimized parameters using the requested
#' \code{curvature} for inference.
#'
#' Conductance coefficients are conditional model associations. Their sign and
#' magnitude depend on covariate coding, other terms, graph construction,
#' response, measurement likelihood, and candidate set. They are not direct
#' estimates of causal effects, habitat suitability, migration, dispersal, or
#' organismal movement rates.
#'
#' For an explanation of how categorical spatial covariates are handled, see
#' \code{details} of \code{\link{conductance_surface}} and the examples below.
#' The dummy coding of categorical covariates is done by the function passed to
#' \code{conductance_model} (e.g.  \code{terradish::loglinear_conductance}).
#'
#' \strong{Large rasters.} For large continuous rasters, two opt-in helpers can
#' reduce runtime. First, build the graph with
#' \code{conductance_surface(..., crop_buffer = )} when focal sites occupy only
#' part of the raster. This removes vertices outside the buffered sampling
#' extent before fitting. Cropping changes resistance: an unpublished
#' development check on one landscape found increases of 15--23\% with a
#' two-cell buffer and 1--2\% with a ten-cell buffer. These values are
#' case-specific. Refit with a larger buffer
#' to assess sensitivity on your landscape. Second, use
#' \code{approximation = "coarse_raster"} with
#' \code{approximation_control = list(factor = c(4, 2), exact_refine = TRUE)}
#' to optimize on one or more aggregated rasters before refining on the original
#' graph. With \code{exact_refine = TRUE}, the returned coefficients and
#' likelihood are from the full-resolution graph; the coarse fits are only
#' starting values. To keep the full-resolution cleanup deliberately short, pass
#' \code{refine_control = NewtonRaphsonControl(maxit = 2, ...)} inside
#' \code{approximation_control}. Exact refinement is required.
#'
#' For spline terms, \code{summary()} reports monotonicity over the covariate
#' range at the focal sites, including the number of derivative sign changes.
#' A monotone curve increases or decreases throughout that range; a
#' nonmonotone curve changes direction. This describes the fitted curve, not
#' a confidence statement about its shape outside or within that range.
#' \code{summary()} also reports whether the curve has a single interior
#' peak, where it lies, and whether it persists across draws from the
#' coefficient uncertainty; see \code{\link{spline_peak_summary}}.
#'
#' \strong{Gaussian scale-aware conductance.}
#' \code{\link{gaussian_smoothed_loglinear_conductance}} can also use
#' \code{approximation = "coarse_raster"}. In that case the Gaussian smoother is
#' rebuilt on each aggregated raster, while the full-resolution sigma bounds and
#' unit conversion are preserved so a warm-started \code{sigma} continues to
#' mean the same map-unit distance at every stage.
#'
#' Currently, all of the built-in conductance models in \code{terradish} use the
#' default contrast coding (e.g. for a categorical covariate with \code{K}
#' factors, the estimated parameters are the \code{K-1} mean differences
#' against a reference category). The intercept is excluded if it is not
#' identifiable.
#'
#' If the resistance contribution is zero, or the formula specifies uniform
#' conductance, conductance coefficients are not identified and their
#' influence, gradient, and Hessian are unavailable. A zero environmental
#' kernel weight does not by itself remove conductance inference.
#'
#' \strong{Convergence and starting values.} Inspect \code{fit$convergence}
#' before interpreting estimates. Code 0 requires a largest absolute projected
#' gradient below \code{ctol}, or an objective change below \code{ftol} together
#' with a projected gradient below \code{sqrt(ctol)}. Code 1 means the iteration
#' limit was reached; code 2 means a stall or failed line search. The projected
#' gradient ignores components pointing outside active parameter bounds.
#' The record includes the criterion, iterations, gradient, boundary status,
#' and whether a restart was attempted. A small objective change alone is not
#' convergence. Also inspect \code{fit$fit$subproblem$convergence} for nuisance
#' optimization. Numerical convergence does not establish model adequacy.
#'
#' If a user-supplied starting point reaches a no-structure boundary, fitting
#' retries the default starting point and keeps the better likelihood. Report
#' starting-value sensitivity when distinct solutions remain plausible:
#' \code{starts} fits the model from several starting points and records
#' each one.
#'
#' @section What a fit records:
#' Every fit carries the evidence needed to judge whether its optimum can be
#' trusted. Read these before the estimates.
#' \describe{
#'   \item{Starts}{\code{\link{terradish_starts}(fit)} lists each starting
#'     point with its convergence codes, log likelihood, largest projected
#'     gradient, run time, and any error, and marks the one reported. A fit
#'     from one start has one row. When several starts converge, compare
#'     their log likelihoods: different optima mean the surface has more than
#'     one local maximum.}
#'   \item{Conductance optimization}{\code{fit$convergence} gives the outer
#'     optimizer's code (0 converged, 1 iteration limit, 2 stall or failed
#'     line search), the stopping criterion, iterations, the largest absolute
#'     projected gradient, whether an estimate sits on a bound, and whether a
#'     restart from the default start was tried.}
#'   \item{Nuisance optimization}{\code{fit$fit$subproblem} records the inner
#'     optimization of the measurement-model parameters at the final
#'     estimate, including its convergence code
#'     (\code{fit$fit$subproblem$convergence}, 0 means converged) and
#'     iteration count.}
#'   \item{Numerical solves}{\code{fit$fit$solver_info} records the linear
#'     solver of the final evaluation: for direct solves, the relative
#'     residual of the graph solve and the number of refinement steps; for
#'     AMG solves, the iterations and residual norms. \code{fit$diagnostics}
#'     adds solver counts and timing. A direct solve whose relative residual
#'     stays above \code{residual_tolerance} after refinement, or an AMG solve
#'     that does not converge, stops the fit instead of returning a result.}
#' }
#' \code{print()} and \code{summary()} show the convergence codes and the
#' number of starts that converged.
#'
#' @return An object of class \code{c("terradish", "radish")}, a list. Most
#'   users need only the methods: \code{summary()} for estimates, standard
#'   errors, and nuisance-parameter intervals,
#'   \code{coef()} and \code{confint()} for conductance coefficients,
#'   \code{conductance()} and \code{plot()} for maps and curves, and
#'   \code{AIC()}, \code{anova()}, or \code{\link{aic_table}} for comparison
#'   (see \code{\link{terradish_methods}}). The list elements are:
#'   \item{call, formula}{The matched call and the model formula.}
#'   \item{fit_settings}{Controls and constraints used for optimization.
#'     Gaussian profiling uses these settings to reproduce the fitted model.}
#'   \item{dim}{Named vector with the number of graph vertices (raster cells),
#'     focal sites, and graph edges.}
#'   \item{convergence}{List describing the conductance optimization:
#'     \code{code} (0 converged, 1 iteration limit reached, 2 stalled or line
#'     search failed), \code{message}, \code{iterations},
#'     \code{max_abs_projected_gradient}, \code{criterion}, \code{boundary}
#'     (\code{TRUE} when an estimate sits on a bound or no resistance
#'     structure was detected), and \code{restarted}. Check
#'     \code{object$convergence$code == 0} before interpreting estimates.}
#'   \item{fit}{The final graph and likelihood evaluation.
#'     \code{object$fit$phi} holds the nuisance (measurement-model) estimates
#'     on the measurement model's internal scale, for example log precision;
#'     \code{summary()} reports them with intervals. \code{object$fit$fitted}
#'     is the expected response matrix among focal sites.
#'     \code{object$fit$subproblem$convergence} is the nuisance optimizer's
#'     code (0 means converged), which should also be 0 before estimates are
#'     interpreted.}
#'   \item{loglik, df, aic}{Maximized log-likelihood, number of estimated
#'     parameters (conductance coefficients plus nuisance parameters), and
#'     \eqn{AIC = -2\ell + 2K}.}
#'   \item{mle}{Conductance estimates (\code{theta}, on the log-conductance
#'     scale per unit of each covariate as supplied to the graph), and the
#'     gradient and Hessian of the log-likelihood at the estimate. Elements
#'     ending in \code{_internal} are on the optimizer's scale.}
#'   \item{submodels}{The conductance-model and measurement-model functions
#'     used for the fit; \code{conductance()} and \code{plot()} reuse them.}
#'   \item{comparison}{The measurement model and likelihood family,
#'     \code{nu}, a copy and a checksum of the response, checksums of the
#'     graph, and the measurement covariate names. \code{\link{aic_table}}
#'     and \code{anova()} use them to check that fits are comparable.}
#'   \item{cost, diagnostics, approximation}{Newton steps and function calls,
#'     solver timing and evaluation diagnostics, and a record of any landmark
#'     or coarse-raster warm start.}
#'   \item{gaussian_scale_info, spline_monotonicity}{Metadata for Gaussian
#'     smoothing and spline conductance terms, or \code{NULL}.}
#'   \item{starts}{Data frame recording each starting point, one row for a
#'     fit from one start; see \code{\link{terradish_starts}}.}
#'   \item{leverage}{Leverage arrays for the response (\code{S}) and spatial
#'     covariates (\code{X}) when \code{leverage = TRUE}, otherwise
#'     \code{NULL} entries.}
#'   \item{storage}{Present only when \code{slim = TRUE}; records the model
#'     closures and leverage arrays that were removed.}
#'
#' @references
#' Peterman WE, Pope NS (2021). The use and misuse of regression models in
#' landscape genetic analyses. Molecular Ecology, 30, 37--47.
#' \doi{10.1111/mec.15716}.
#'
#' Clarke RT, Rothery P, Raybould AF (2002). Confidence limits for regression
#' relationships between distance matrices: estimating gene flow with distance.
#' Journal of Agricultural, Biological, and Environmental Statistics, 7,
#' 361--372. \doi{10.1198/108571102320}.
#'
#' Hanks EM, Hooten MB (2013). Circuit theory and model-based inference for
#' landscape connectivity. Journal of the American Statistical Association,
#' 108, 22--33. \doi{10.1080/01621459.2012.724647}.
#'
#' @seealso \code{\link{conductance_surface}} to build \code{data},
#'   \code{\link{terradish_methods}} and \code{\link{terradish_inference}} to
#'   read a fit, \code{\link{terradish_conductance_model_factory}} and
#'   \code{\link{terradish_measurement_model}} for the model choices.
#'
#' @family model fitting
#'
#' @examples
#' \donttest{
#' library(terra)
#'
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' coords <- terra::unwrap(melip.coords)
#'
#' # Name the layers first, then scale them. Scaling avoids numeric overflow
#' # and makes each coefficient a per-standard-deviation effect.
#' names(covariates) <- c("altitude", "forestcover")
#' covariates <- scale_covariates(covariates)
#'
#' # A few melip sites share a raster cell; keep one site per cell.
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' coords <- coords[keep]
#' Fst <- melip.Fst[keep, keep]
#'
#' # Build the graph (eight neighbors by default).
#' surface <- conductance_surface(covariates, coords)
#'
#' # MLPE (the default) accounts for pairs that share a sampling site.
#' fit_mlpe <- terradish(Fst ~ altitude + forestcover, data = surface,
#'                       measurement_model = mlpe)
#' fit_mlpe$convergence$code   # 0 means converged; check before reading on
#' summary(fit_mlpe)
#' exp(coef(fit_mlpe))         # conductance multiplier per one SD
#'
#' # Least squares ignores shared-site dependence; useful for exploration.
#' fit_ls <- terradish(Fst ~ altitude + forestcover, data = surface,
#'                     measurement_model = leastsquares)
#'
#' # Conductance surface with a 95% pointwise interval
#' fitted_conductance <- conductance(surface, fit_mlpe, quantile = 0.95)
#'
#' # Test for an interaction using a likelihood-ratio test
#' fit_mlpe_interaction <- terradish(Fst ~ forestcover * altitude,
#'                                   data = surface, measurement_model = mlpe)
#' anova(fit_mlpe, fit_mlpe_interaction)
#'
#' # Test against the uniform-conductance (isolation by distance) model
#' fit_mlpe_ibd <- terradish(Fst ~ 1, data = surface, measurement_model = mlpe)
#' anova(fit_mlpe, fit_mlpe_ibd)
#'
#' # Categorical covariates must be factor-valued layers; see the Details
#' # section of the conductance_surface() help page.
#' forestcover <- terra::unwrap(melip.forestcover)
#' forestcover_class <- cut(terra::values(forestcover)[, 1],
#'                          breaks = c(0, 1/6, 1/3, 1))
#' forestcover_cat <- terra::setValues(forestcover,
#'                                     as.integer(forestcover_class))
#' # The label column after ID becomes the active category and names the levels.
#' levels(forestcover_cat) <- data.frame(ID = 1:3,
#'                                       cover = levels(forestcover_class))
#'
#' covariates_cat <- c(forestcover_cat, covariates[["altitude"]])
#' names(covariates_cat) <- c("forestcover", "altitude")
#' surface_cat <- conductance_surface(covariates_cat, coords)
#'
#' # Coefficients for forestcover are contrasts against the first class.
#' fit_mlpe_cat <- terradish(Fst ~ forestcover + altitude, surface_cat,
#'                           measurement_model = mlpe)
#' summary(fit_mlpe_cat)
#' }
#' @export

#' @template wishart-nu
terradish <- function(formula, 
                   data,
                   conductance_model = loglinear_conductance, 
                   measurement_model = mlpe, 
                   nu = NULL, 
                   theta = NULL,
                   leverage = FALSE, 
                   nonnegative = TRUE, 
                   conductance = TRUE, 
                   optimizer = c("newton", "bfgs", "auto"),
                   verbose = FALSE,
                   control = NewtonRaphsonControl(ctol = 1e-6, ftol = 1e-6),
                   validate = FALSE,
                   cores = 1L,
                   curvature = c("exact", "gauss_newton"),
                   solver = c("direct", "auto", "amg"),
                   solver_control = NULL,
                   approximation = c("none", "landmark", "coarse_raster"),
                   approximation_control = NULL,
                   measurement_control = NULL,
                   slim = FALSE,
                   starts = NULL)
{
  # Raise the unused-covariate warning once for this call, not once per
  # internal refit (see .unused_covariate_state).
  .unused_covariate_scope_open()
  on.exit(.unused_covariate_scope_close(), add = TRUE)
  # For the start record (fit$starts).
  entry_time <- proc.time()[["elapsed"]]
  theta_supplied <- !is.null(theta)
  requested_leverage <- leverage
  stopifnot(inherits(formula, "formula"))
  stopifnot(inherits(data, c("terradish_graph", "radish_graph")))
  stopifnot(inherits(conductance_model, c("terradish_conductance_model_factory",
                                          "radish_conductance_model_factory")))
  stopifnot(inherits(measurement_model, c("terradish_measurement_model",
                                          "radish_measurement_model")))
  stopifnot(length(cores) == 1, is.numeric(cores), cores >= 1)
  if (!is.logical(slim) || length(slim) != 1L || is.na(slim))
    stop("`slim` must be TRUE or FALSE.", call. = FALSE)
  if (!isTRUE(conductance))
    stop("`conductance = FALSE` is not currently supported.", call. = FALSE)
  # `validate` never did anything in terradish(). Say so plainly and carry on
  # with the fit unchanged.
  if (!identical(validate, FALSE))
  {
    warning("The `validate` argument of terradish() is deprecated and ignored: ",
            "numerical leverage validation is not implemented. ",
            "The argument will be removed in a future release.",
            call. = FALSE)
    validate <- FALSE
  }

  # `verbose` is the simple switch; `control$verbose` is the fine-grained one.
  # Supplying `verbose` explicitly wins, so `terradish(..., verbose = TRUE)`
  # turns the trace on whatever the control object says, while an untouched
  # `verbose` leaves a hand-built control alone. It deliberately does not touch
  # `ls.control$verbose`: the line-search trace is far noisier and is a
  # separate opt-in via NewtonRaphsonControl(ls.control = ...).
  if (!missing(verbose))
  {
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
      stop("`verbose` must be TRUE or FALSE.", call. = FALSE)
    control$verbose <- verbose
  }

  # Several starting points: fit from each one with every other argument
  # unchanged, record each attempt, and return the selected fit.
  if (!is.null(starts))
  {
    if (theta_supplied)
      stop("Supply starting values through `theta` or `starts`, not both.",
           call. = FALSE)
    starts <- .terradish_check_starts(starts)
    if (!length(attr(terms(.terradish_rhs(formula)), "term.labels")))
      stop("`starts` needs conductance terms; this formula has none.", call. = FALSE)
    # Read the response once, where a single fit would read it.
    response <- .terradish_response(formula, parent.frame())
    start_formula <- stats::as.formula(
      call("~", quote(S), .terradish_rhs(formula)[[2L]]),
      env = list2env(list(S = response), parent = environment(formula)))
    fit_from <- function(start)
      terradish(start_formula, data = data,
        conductance_model = conductance_model,
        measurement_model = measurement_model, nu = nu, theta = start,
        leverage = leverage, nonnegative = nonnegative,
        conductance = conductance, optimizer = optimizer, control = control,
        cores = cores, curvature = curvature, solver = solver,
        solver_control = solver_control, approximation = approximation,
        approximation_control = approximation_control,
        measurement_control = measurement_control, slim = slim)
    out <- .terradish_fit_from_starts(starts, fit_from)
    out$call <- match.call()
    return(out)
  }

  solver <- match.arg(solver)
  .terradish_parallel_notice(data, cores, solver, solver_control)
  curvature <- match.arg(curvature)
  approximation <- match.arg(approximation)

  S <- .terradish_response(formula, parent.frame())
  if (identical(attr(S, "diagonal", exact = TRUE), "within"))
    warning("This response uses diagonal = 'within', whose diagonal is on another scale. Reconstruct it with diagonal = 'gower' before interpreting covariance fits.", call. = FALSE)
  S <- .validate_measurement_response(measurement_model, S, graph = data)
  formula <- .terradish_rhs(formula)
  is_ibd <- length(attr(terms(formula), "term.labels")) == 0L

  # "conductance_model" (a factory) is then responsible for parsing formula,
  # constructing design matrix, and returning actual "conductance_model"
  conductance_model_factory <- conductance_model
  rebuild_conductance_model_for_surface <- .conductance_model_factory_attr(
    conductance_model_factory,
    "rebuild_for_surface",
    NULL
  )
  if (identical(approximation, "coarse_raster") &&
      isTRUE(.conductance_model_factory_attr(conductance_model_factory,
                                             "requires_fixed_graph", FALSE)) &&
      is.null(rebuild_conductance_model_for_surface))
    stop("`approximation = \"coarse_raster\"` is not currently supported for this conductance model")
  if (is_ibd) conductance_model_factory <- loglinear_conductance
  .validate_conductance_graph(conductance_model_factory, data)
  conductance_model <- conductance_model_factory(formula, data$x)
  if (isTRUE(attr(conductance_model, "smooth_loglinear", exact = TRUE)))
    conductance_model_factory <- attr(conductance_model, "plot_factory", exact = TRUE)
  conductance_model_user <- .externalize_conductance_model(conductance_model)
  conductance_supports_partial <- !identical(
    attr(conductance_model, "supports_partial", exact = TRUE),
    FALSE
  )

  # initialize theta
  default <- attr(conductance_model, "default")
  bounds <- .conductance_model_bounds(conductance_model)
  if (is.null(theta))
    theta <- default
  else
  {
    theta <- .conductance_model_to_internal(.theta_input(theta, conductance_model),
                                           conductance_model)
  }
  if (any(theta < bounds$lower | theta > bounds$upper))
    stop("Starting values in `theta` must lie within the conductance-model bounds",
         call. = FALSE)
  started_at_default <- isTRUE(all.equal(as.numeric(theta), as.numeric(default)))

  optimizer <- .resolve_terradish_optimizer(match.arg(optimizer), length(theta),
                                           conductance_model_factory = conductance_model_factory)
  if (isTRUE(leverage) && !conductance_supports_partial)
  {
    if (isTRUE(attr(conductance_model, "gaussian_scale", exact = TRUE)))
      warning("Leverage diagnostics are not available for Gaussian scale-aware conductance because `partial_X` currently assumes a one-to-one mapping between conductance parameters and design-matrix covariates; models with separate sigma parameters do not satisfy that contract.",
              call. = FALSE)
    else
      warning("Leverage diagnostics are not available for this conductance model; skipping `partial_X` calculations.",
              call. = FALSE)
    leverage <- FALSE
  }
  fcalls    <- new("FunctionCall", count = 0L)
  diagnostics <- .terradish_new_diagnostics()
  fit_control <- control
  fit_control$diagnostics <- NULL
  control$diagnostics <- diagnostics
  worker_pool <- if (as.integer(cores) > 1L && .use_namespace_workers())
    .terradish_new_worker_pool(cores)
  else
    NULL
  if (!is.null(worker_pool))
    on.exit(.terradish_stop_worker_pool(worker_pool), add = TRUE)
  make_optfn <- function(eval_data,
                         eval_S,
                         phi_state,
                         solver_state,
                         eval_conductance_model = conductance_model,
                         eval_measurement_model = measurement_model)
  {
    # Landmark subsetting drops matrix attributes, so validate and mark each
    # stage once before the optimizer evaluates it repeatedly.
    eval_S <- .validate_measurement_response(eval_measurement_model, eval_S, graph = eval_data)
    function(par, gradient, hessian)
    {
      fcalls$count <- fcalls$count + 1L
      current_solver_control <- .terradish_solver_control_for_phase(
        solver = solver,
        solver_control = solver_control,
        eval_count = fcalls$count,
        final = FALSE
      )
      fit <- terradish_algorithm(f = eval_conductance_model,
                              g = eval_measurement_model,
                              s = eval_data,
                              S = eval_S,
                              nu = nu,
                              phi = phi_state$value,
                              theta = c(par),
                              gradient = gradient,
                              hessian = hessian,
                              partial = FALSE,
                              nonnegative = nonnegative,
                              cores = cores,
                              curvature = curvature,
                              solver = solver,
                              solver_control = current_solver_control,
                              solver_warm_start = solver_state$warm_start,
                              solver_reuse_state = solver_state$reuse_state,
                              measurement_control = measurement_control,
                              worker_pool = worker_pool)
      phi_state$value <- fit$phi
      solver_state$warm_start <- fit$solver_warm_start
      solver_state$reuse_state <- fit$solver_reuse_state
      .terradish_record_algorithm_diagnostics(
        diagnostics,
        fit,
        objective = TRUE,
        gradient = gradient,
        hessian = hessian,
        partial = FALSE
      )
      fit
    }
  }

  approximation_info <- list(type = "none", used = FALSE)

  if (!is_ibd)
  {
    measurement_model_name <- .terradish_measurement_model_name(measurement_model)
    landmark_problem <- NULL
    coarse_problem <- NULL
    if (identical(approximation, "landmark"))
    {
      landmark_problem <- .terradish_landmark_subset(data, S, approximation_control = approximation_control)
      if (isTRUE(landmark_problem$used) &&
          isTRUE(landmark_problem$control$exact_refine) &&
          identical(measurement_model_name, "leastsquares"))
      {
        approximation_info <- list(
          type = "landmark",
          used = FALSE,
          stage = "disabled_for_leastsquares_exact_refine",
          n_landmarks = landmark_problem$control$n_landmarks,
          full_focal = nrow(S),
          focal_fraction = landmark_problem$control$n_landmarks / nrow(S),
          method = landmark_problem$control$method,
          landmark_index = landmark_problem$index,
          exact_refine = TRUE,
          refine_guard = "disabled_for_leastsquares"
        )
        landmark_problem <- NULL
      }
    }
    else if (identical(approximation, "coarse_raster"))
    {
      coarse_problem <- .coarse_raster_surface(
        data,
        approximation_control = approximation_control
      )
      approximation_info <- list(
        type = "coarse_raster",
        used = isTRUE(coarse_problem$used),
        stage = if (isTRUE(coarse_problem$used) &&
                    isTRUE(coarse_problem$control$exact_refine))
          "coarse_then_exact_refine"
        else if (isTRUE(coarse_problem$used))
          "optimization_only"
        else
          "skipped_factor_1",
        factor = coarse_problem$control$factor,
        n_levels = length(coarse_problem$stages),
        directions = coarse_problem$control$directions,
        full_vertices = coarse_problem$full_vertices,
        coarse_vertices = coarse_problem$coarse_vertices,
        full_focal = nrow(S),
        duplicate_demes = coarse_problem$duplicate_demes,
        unique_demes = coarse_problem$unique_demes,
        exact_refine = isTRUE(coarse_problem$control$exact_refine)
      )
    }

    iters <- 0L
    exact_phi_state <- new.env(parent = emptyenv())
    exact_phi_state$value <- NULL
    exact_solver_state <- new.env(parent = emptyenv())
    exact_solver_state$warm_start <- NULL
    exact_solver_state$reuse_state <- NULL
    exact_control <- control
    exact_control_source <- "shared"
    coarse_stage_details <- NULL
    exact_refine_steps <- NA_integer_

    if (!is.null(landmark_problem) && isTRUE(landmark_problem$used))
    {
      approximation_info <- list(
        type = "landmark",
        used = TRUE,
        stage = "optimization_only",
        n_landmarks = landmark_problem$control$n_landmarks,
        full_focal = nrow(S),
        focal_fraction = landmark_problem$control$n_landmarks / nrow(S),
        method = landmark_problem$control$method,
        landmark_index = landmark_problem$index,
        exact_refine = isTRUE(landmark_problem$control$exact_refine)
      )

      approx_phi_state <- new.env(parent = emptyenv())
      approx_phi_state$value <- NULL
      approx_solver_state <- new.env(parent = emptyenv())
      approx_solver_state$warm_start <- NULL
      approx_solver_state$reuse_state <- NULL

      subsetter <- attr(measurement_model, "subsetter", exact = TRUE)
      if (!is.function(subsetter) &&
          !any(vapply(list(leastsquares, mlpe, wishart_covariance, generalized_wishart),
                       identical, logical(1), measurement_model)))
        .terradish_unavailable("Landmark warm start", "missing_measurement_subsetter",
          "A custom measurement model needs a subsetter for landmark warm starts.")
      landmark_model <- .terradish_measurement_model(measurement_model,
                                                      subset = landmark_problem$index)
      approx_problem <- .run_terradish_optimizer(
        theta = theta,
        optfn = make_optfn(landmark_problem$data, landmark_problem$S,
                           approx_phi_state, approx_solver_state,
                           eval_measurement_model = landmark_model),
        optimizer = optimizer,
        control = control,
        lower = bounds$lower,
        upper = bounds$upper
      )
      iters <- iters + approx_problem$iters
      theta <- c(approx_problem$par)
      names(theta) <- names(default)

      exact_phi_state$value <- approx_phi_state$value
      exact_solver_state$reuse_state <- approx_solver_state$reuse_state
    }
    else if (!is.null(coarse_problem) && isTRUE(coarse_problem$used))
    {
      approx_phi_state <- new.env(parent = emptyenv())
      approx_phi_state$value <- NULL
      coarse_stage_details <- vector("list", length(coarse_problem$stages))
      names(coarse_stage_details) <- names(coarse_problem$stages)

      for (stage_name in names(coarse_problem$stages))
      {
        stage <- coarse_problem$stages[[stage_name]]
        coarse_conductance_model <- if (!is.null(rebuild_conductance_model_for_surface))
          rebuild_conductance_model_for_surface(
            formula,
            stage$surface,
            reference_model = conductance_model
          )
        else
          conductance_model_factory(formula, stage$surface$x)
        coarse_bounds <- .conductance_model_bounds(coarse_conductance_model)
        approx_solver_state <- new.env(parent = emptyenv())
        approx_solver_state$warm_start <- NULL
        approx_solver_state$reuse_state <- NULL

        approx_problem <- .run_terradish_optimizer(
          theta = theta,
          optfn = make_optfn(stage$surface,
                             S,
                             approx_phi_state,
                             approx_solver_state,
                             eval_conductance_model = coarse_conductance_model),
          optimizer = optimizer,
          control = control,
          lower = coarse_bounds$lower,
          upper = coarse_bounds$upper
        )
        iters <- iters + approx_problem$iters
        theta <- c(approx_problem$par)
        names(theta) <- names(default)
        coarse_stage_details[[stage_name]] <- list(
          factor = stage$factor,
          vertices = stage$coarse_vertices,
          duplicate_demes = stage$duplicate_demes,
          unique_demes = stage$unique_demes,
          optimizer_steps = approx_problem$iters
        )
      }

      # The coarse graph has a different dimension, so only transfer the
      # nuisance-parameter warm start to the exact full-resolution stage.
      exact_phi_state$value <- approx_phi_state$value
      if (isTRUE(coarse_problem$control$exact_refine) &&
          !is.null(coarse_problem$control$refine_control))
      {
        exact_control <- coarse_problem$control$refine_control
        exact_control$diagnostics <- diagnostics
        exact_control_source <- "custom"
      }
    }

    if (!isTRUE(approximation_info$used) || isTRUE(approximation_info$exact_refine))
    {
      exact_problem <- .run_terradish_optimizer(
        theta = theta,
        optfn = make_optfn(data, S, exact_phi_state, exact_solver_state),
        optimizer = optimizer,
        control = exact_control,
        lower = bounds$lower,
        upper = bounds$upper
      )
      iters <- iters + exact_problem$iters
      theta <- c(exact_problem$par)
      names(theta) <- names(default)
      if (!is.null(coarse_problem) && isTRUE(coarse_problem$used))
        exact_refine_steps <- exact_problem$iters
    }

    if (identical(approximation_info$type, "coarse_raster") &&
        isTRUE(approximation_info$used))
    {
      approximation_info$stages <- coarse_stage_details
      approximation_info$coarse_steps <- sum(vapply(coarse_stage_details,
                                                    `[[`,
                                                    integer(1),
                                                    "optimizer_steps"))
      approximation_info$refine_steps <- if (isTRUE(approximation_info$exact_refine))
        exact_refine_steps
      else
        0L
      approximation_info$refine_control <- if (isTRUE(approximation_info$exact_refine))
        exact_control_source
      else
        "not_used"
    }
  }
  else
  {
    iters <- 0L
    theta <- c(default)
    exact_phi_state <- new.env(parent = emptyenv())
    exact_phi_state$value <- NULL
    exact_solver_state <- new.env(parent = emptyenv())
    exact_solver_state$warm_start <- NULL
    exact_solver_state$reuse_state <- NULL
  }

  final_solver_control <- .terradish_solver_control_for_phase(
    solver = solver,
    solver_control = solver_control,
    eval_count = fcalls$count,
    final = TRUE
  )
  fit <- terradish_algorithm(f = conductance_model, g = measurement_model, 
                          s = data, S = S, nu = nu, theta = theta, phi = exact_phi_state$value,
                          gradient = TRUE, hessian = TRUE, partial = leverage,
                          nonnegative = nonnegative, cores = cores,
                          curvature = curvature,
                          solver = solver, solver_control = final_solver_control,
                          solver_warm_start = exact_solver_state$warm_start,
                          solver_reuse_state = exact_solver_state$reuse_state,
                          measurement_control = measurement_control,
                          worker_pool = worker_pool)
  .terradish_record_algorithm_diagnostics(
    diagnostics,
    fit,
    objective = TRUE,
    gradient = TRUE,
    hessian = TRUE,
    partial = leverage
  )
  fit$solver_warm_start <- NULL
  fit$solver_reuse_state <- NULL

  fit$response <- .response_without_check(S)
  fit$site_ids <- data$site_ids
  if (is.null(fit$site_ids)) fit$site_ids <- .matrix_site_ids(S, "Response")
  fit$gradient_internal <- fit$gradient
  fit$hessian_internal <- fit$hessian
  fit$gradient <- .conductance_model_gradient_to_external(fit$gradient, conductance_model)
  fit$hessian <- .conductance_model_hessian_to_external(fit$hessian, conductance_model)
  theta_external <- .conductance_model_to_external(theta, conductance_model)
  # attach parameter names so users can index hessian by name
  if (!is.null(names(theta_external)))
    dimnames(fit$hessian) <- list(names(theta_external), names(theta_external))

  no_coef <- .no_structure_boundary(fit) || is_ibd
  # Recover the nuisance block of the joint inverse information under the
  # shared observed-information policy. The existing phi_hessian is
  # conditional on theta; this adds uncertainty from theta. Unusable
  # information gives a missing matrix with its status.
  phi_names <- rownames(fit$phi)
  if (is.null(phi_names)) phi_names <- as.character(seq_len(NROW(fit$phi)))
  omitted <- c(if (isTRUE(fit$rho_boundary)) "rho",
               if (isTRUE(fit$residual_variance_zero_limit)) "sigma")
  fit$phi_vcov_joint <- .information_covariance(fit$phi_hessian, phi_names, omit = omitted)
  if (is.null(attr(fit$phi_vcov_joint, "status", exact = TRUE)) &&
      !no_coef && !is.null(fit$phi_sensitivity))
  {
    theta_names <- names(theta)
    if (is.null(theta_names)) theta_names <- as.character(seq_along(theta))
    theta_vcov <- .information_covariance(fit$hessian_internal, theta_names)
    status <- attr(theta_vcov, "status", exact = TRUE)
    fit$phi_vcov_joint <- if (is.null(status))
      fit$phi_vcov_joint + fit$phi_sensitivity %*% theta_vcov %*% t(fit$phi_sensitivity)
    else
      .with_result_status(fit$phi_vcov_joint * NA_real_, status$code, status$reason)
  }

  # calculate leverage for genetic distance and spatial covariates
  leverage <- leverage && !no_coef
  if (leverage)
  {
    ihess      <- .safe_hessian_inverse(fit$hessian)
    leverage_S <- -matrix(fit$partial_S, length(S), length(theta_external)) %*% ihess
    leverage_S <- array(leverage_S, dim = c(nrow(S), ncol(S), length(theta_external)))
    for (k in seq_along(theta_external))
      leverage_S[, , k] <- (leverage_S[, , k] + t(leverage_S[, , k])) / 2
    leverage_X <- array(NA, dim = dim(fit$partial_X))
    for (k in seq_along(theta_external))
      leverage_X[,,k] <- -fit$partial_X[,,k] %*% ihess
    dimnames(leverage_S) <- list(fit$site_ids, fit$site_ids, names(theta_external))
    dimnames(leverage_X) <- list(NULL, names(theta_external), names(theta_external))
  }
  leverage_reason <- if (!isTRUE(requested_leverage)) "Leverage was not requested."
    else if (!conductance_supports_partial) "The conductance factory does not supply the required predictor derivatives."
    else if (no_coef) "The fit has no estimated conductance coefficients."
    else NULL
  # Both arrays are skipped together, so name the predictor limit as the cause
  # when it also removes response leverage.
  response_leverage_reason <- if (isTRUE(requested_leverage) && !conductance_supports_partial)
    "Response leverage is computed only with predictor leverage, which this conductance factory does not support."
    else leverage_reason
  num_leverage_S <- NULL
  num_leverage_X <- NULL

  # numerical validation of derivatives
  # `validate` was reset to FALSE with a deprecation warning at entry.
  validate <- FALSE

  out <- list(call           = match.call(),
              formula        = formula,
              dim            = c("vertices" = nrow(data$x),
                                 "focal"    = nrow(S),
                                 "edge"     = ncol(data$adj)),
              cost           = c("newton_steps"   = iters,
                                 "function_calls" = fcalls$count + 1),
              diagnostics    = .terradish_diagnostics_snapshot(diagnostics),
              gaussian_scale_info = attr(conductance_model, "gaussian_scale_info", exact = TRUE),
              spline_monotonicity = if (no_coef) NULL else
                .spline_monotonicity(conductance_model, theta_external, data$x[data$demes, , drop = FALSE]),
              convergence = list(
                code = if (is_ibd) 0L else exact_problem$convergence,
                message = if (is_ibd) "no conductance parameters" else
                  c("converged", "iteration limit reached", "stalled or line search failed")[exact_problem$convergence + 1L],
                iterations = iters,
                max_abs_projected_gradient = if (is_ibd) 0 else exact_problem$max_abs_projected_gradient,
                criterion = if (is_ibd) "no_conductance_parameters" else exact_problem$criterion,
                boundary = fit$boundary || (!is_ibd && exact_problem$boundary),
                restarted = FALSE),
              fit_settings   = list(nonnegative = nonnegative, optimizer = optimizer,
                                    control = fit_control,
                                    measurement_control = measurement_control,
                                    solver = solver, solver_control = solver_control,
                                    curvature = curvature, cores = cores),
              submodels      = list("f" = conductance_model_user,
                                    "f_internal" = conductance_model,
                                    "f_factory" = conductance_model_factory,
                                    "g" = measurement_model),
              fit            = fit,
              loglik         = -fit$objective,
              df             = (!no_coef)*length(theta_external) + length(fit$phi),
              aic            = 2*fit$objective + 2*(!no_coef)*length(theta_external) + 2*length(fit$phi),
              mle            = list("theta"    = if(no_coef) NULL else theta_external,
                                    "theta_internal" = if(no_coef) NULL else theta,
                                    "gradient" = if(no_coef) NULL else -fit$gradient,
                                    "gradient_internal" = if(no_coef) NULL else -fit$gradient_internal,
                                    "hessian"  = if(no_coef) NULL else -fit$hessian,
                                    "hessian_internal" = if(no_coef) NULL else -fit$hessian_internal),
              approximation  = approximation_info,
              comparison     = .terradish_comparison_contract(
                measurement_model = measurement_model,
                nu = nu
              ),
              leverage       = list("S" = if(!leverage) NULL else leverage_S,
                                    "status" = list(response = response_leverage_reason, predictor = leverage_reason),
                                    "X" = if(!leverage) NULL else leverage_X,
                                    "validate" = if(!validate || !leverage) NULL 
                                                 else list("S" = num_leverage_S,
                                                           "X" = num_leverage_X))
              )
  class(out) <- c("terradish", "radish")
  out$comparison$graph <- .graph_fingerprint(data)
  out$comparison$graph_domain <- .graph_domain_fingerprint(data, sites = out$fit$site_ids)
  out$comparison$observations_id <- .response_fingerprint(out$fit$response)
  out$comparison$measurement_columns <- .measurement_columns(measurement_model)
  if (.no_structure_boundary(fit) && !started_at_default && !is_ibd) {
    restart_formula <- stats::as.formula(call("~", quote(S), formula[[2L]]),
      env = list2env(list(S = S), parent = environment(formula)))
    retry <- terradish(restart_formula, data = data,
      conductance_model = conductance_model_factory, measurement_model = measurement_model,
      theta = NULL, nu = nu, control = control, optimizer = optimizer,
      leverage = requested_leverage, nonnegative = nonnegative,
      validate = validate, cores = cores, curvature = curvature,
      solver = solver, solver_control = solver_control, approximation = approximation,
      approximation_control = approximation_control, measurement_control = measurement_control,
      verbose = verbose, slim = FALSE)
    original_call <- out$call
    if (retry$loglik > out$loglik) out <- retry
    out$call <- original_call
    out$convergence$restarted <- TRUE
  }
  if (.no_structure_boundary(out$fit))
    warning("Optimum has no detectable resistance structure; conductance coefficients are not identified.",
            call. = FALSE)
  # A fit from one start records that start; terradish(starts = ) replaces
  # this with one row per start.
  out$starts <- .terradish_start_row(if (theta_supplied) "theta" else "default",
                                     out, proc.time()[["elapsed"]] - entry_time, "")
  out$starts$selected <- TRUE
  if (isTRUE(slim)) slim_terradish(out) else out
}

#' Legacy radish fit wrapper
#'
#' Deprecated compatibility wrapper retained for older code that still calls
#' \code{radish()}.
#'
#' @param ... Arguments passed through the deprecated \code{radish()}
#'   compatibility wrapper to \code{\link{terradish}}.
#' @name legacy_radish_fit_wrapper
#' @seealso \code{\link{radish_compatibility}}
#' @inherit terradish return
#' @keywords internal
NULL

#' @rdname legacy_radish_fit_wrapper
#' @export
radish <- function(...)
{
  .terradish_deprecate("radish", "terradish")
  .terradish_forward_call(match.call(), "terradish")
}

#' Print, summarize, compare, and extract from a fitted model
#'
#' S3 methods for working with fitted objects returned by \code{\link{terradish}}
#' and summaries returned by \code{\link[base:summary]{summary()}}.
#'
#' @param x A fitted \code{terradish} object.
#' @param object,alternative Fitted \code{terradish} objects.
#' @param digits Number of digits to print.
#' @param signif.stars Should significance stars be printed in coefficient
#'   tables?
#' @param type Type of fitted values to return: \code{"response"} (default)
#'   gives the expected response matrix on the scale of the data (genetic
#'   distance or covariance, according to the measurement model),
#'   \code{"distance"} gives the fitted resistance distances among focal
#'   sites, and \code{"covariance"} gives the fitted graph covariance (the
#'   focal-site block of the generalized inverse of the graph Laplacian).
#' @param nsim Number of simulated response matrices to generate.
#' @param seed Optional random seed. \code{simulate()} uses it for its
#'   draws, and \code{summary()} for the coefficient draws behind the spline
#'   peak support (see \code{\link{spline_peak_summary}}). When a seed is
#'   supplied, the method calls \code{set.seed(seed)} first. With the default
#'   \code{NULL}, the method sets no seed and the draws continue the current
#'   random-number stream. Neither method saves or restores the stream.
#' @param k Penalty multiplier supplied to \code{AIC()}.
#' @param method Simulation method. \code{"permutation"} permutes both site
#'   dimensions of the residual matrix together and adds the fitted mean.
#'   \code{"parametric"} draws under the fitted Gaussian or Wishart likelihood.
#'   Wishart draws are made on centered site contrasts, the scale the
#'   likelihood fits, with the fit's \code{nu}. The variance of a parametric
#'   distance draw includes
#'   MLPE shared-site correlation when the model estimates it.
#' @param conf.level Confidence level for nuisance-parameter confidence
#'   intervals reported by \code{summary()}.  These intervals are conditional on
#'   the fitted conductance surface. \code{confint()} calls the same quantity
#'   \code{level}; \code{conductance()} and \code{plot()} call it
#'   \code{quantile}.
#' @param ... Additional arguments passed through to generic methods.
#'
#' @details
#' \strong{Reading \code{summary()}.} The coefficient table reports each
#' conductance coefficient on the log-conductance scale with its Wald
#' standard error, z value, and p value; \code{exp()} of an estimate is the
#' multiplicative change in conductance per unit of the covariate. Use
#' \code{\link[=terradish_inference]{confint()}} for intervals on the
#' conductance coefficients. The nuisance table reports the measurement-model
#' parameters with conditional Wald intervals.
#'
#' Parameter names repeat across measurement models with different meanings.
#' In \code{\link{mlpe}} and \code{\link{leastsquares}}, \code{tau} is the log
#' residual precision. In \code{\link{wishart_covariance}} and
#' \code{\link{generalized_wishart}}, \code{tau} is the nonnegative multiplier
#' on the graph covariance and \code{sigma} is the log nugget variance. See
#' the parameter glossary in \code{\link{terradish-package}}.
#'
#' Nuisance-parameter estimates and intervals from \code{summary()} remain on
#' the parameterization used by the measurement model. For example, MLPE
#' \code{tau} is log precision and its stored \code{rho} is unconstrained; the
#' actual shared-site correlation is \eqn{\text{plogis}(\rho)/2}. Consult the
#' selected measurement-model help page before interpreting \code{phi}.
#' For a verified numerical zero residual-variance limit in a Wishart fit,
#' \code{summary()} retains the finite log-scale representation of \code{sigma}
#' but suppresses its Wald standard error and interval. A zero residual variance
#' does not imply a zero graph contribution.
#' Covariance-response residuals are centered on both site dimensions:
#' \eqn{H(S-\Sigma)H}, where \eqn{H} is the site-centering matrix. Fitted
#' covariance matrices retain their full \eqn{n\times n} form.
#'
#' \code{anova()} is a likelihood-ratio test for nested conductance formulas
#' fitted to the same response, sites, graph, conductance-model factory,
#' and measurement model; Wishart fits must also use the same
#' \code{nu}. Unlike \code{\link{aic_table}}, which needs only a common graph
#' domain, it requires the same covariate values, so fit both models to one
#' graph. Both fits must record successful outer and final nuisance
#' convergence and keep their model closures, and fits with missing
#' diagnostics must be refit. The function checks
#' formula-term nesting, but the analyst must
#' still verify that the full measurement and conductance parameterization is
#' substantively nested. Its chi-squared reference distribution assumes the
#' tested parameters are regular interior parameters. It can be unreliable when
#' a null value is on a parameter boundary or other regularity conditions fail;
#' use a justified alternative or simulation calibration in those cases.
#' One boundary case is handled automatically: when the larger model adds
#' only Wishart environmental kernel weights (\code{lambda_*}, which are
#' bounded at zero), \code{anova()} warns and reports a chi-bar-square
#' reference with binomial weights instead of the ordinary chi-square. The
#' table heading names the reference distribution that was used.
#'
#' @return
#' \itemize{
#'   \item \code{print()} returns its input invisibly after printing it.
#'   \item \code{summary()} returns a list of class \code{summary.terradish}
#'     (also \code{summary.radish}). Its main elements are \code{ztable}
#'     (conductance estimates on the log-conductance scale, standard errors,
#'     z values, and p values), \code{vcov} and \code{vcor} (their covariance
#'     and correlation matrices), \code{phi} and \code{phi_table}
#'     (nuisance-parameter estimates, standard errors, and intervals on the
#'     measurement model's scale, conditional on the fitted conductance
#'     surface), \code{phi_vcov}, \code{phi_at_bound} (flags for kernel
#'     weights at zero), \code{convergence}, \code{boundary} and
#'     \code{no_structure_boundary}, \code{loglik}, \code{df}, \code{aic},
#'     \code{gradnorm}, \code{fcalls}, \code{iters}, \code{diagnostics},
#'     \code{call}, and \code{dim}. \code{nuisance_convergence} records the
#'     final measurement optimization code. \code{inference} explains
#'     unavailable or diagnostic Wald uncertainty. \code{ibe_ratio} holds the output of
#'     \code{\link{terradish_ibe_ratio}} (zero rows without environmental
#'     terms). Gaussian scale fits add \code{sigma_table}, with one row per
#'     smoothing scale: the estimate and standard error in map units, the
#'     fitting bounds, and a \code{near_bound} flag for estimates within one
#'     percent of a bound. Spline fits add \code{spline_monotonicity}, the
#'     shape of each fitted curve over the focal-site covariate range, and
#'     \code{spline_peak}, the output of \code{\link{spline_peak_summary}}
#'     with its defaults: whether the curve has a unique interior maximum
#'     (\code{interior_peak}), where (\code{peak_location}), the fraction of
#'     500 coefficient draws that share one (\code{peak_draw_fraction}),
#'     whether that fraction reaches 0.95 (\code{peak_supported}), and the
#'     spread of the maximizing value across draws. A supported peak is a
#'     property of the fitted association, not a habitat optimum. Supply
#'     \code{seed} for reproducible draw fractions; without it, the draws
#'     continue the current random-number stream.
#'     \code{starts} is the start record of \code{\link{terradish_starts}}.
#'   \item \code{coef()} returns a named numeric vector of fitted conductance
#'     coefficients on the log-conductance scale, or an empty vector when
#'     they are unidentified.
#'   \item \code{fitted()} returns a numeric focal-site matrix of expected
#'     responses, resistance distances, or graph covariances, selected by
#'     \code{type}.
#'   \item \code{simulate()} returns a numeric response matrix for
#'     \code{nsim = 1}, or a three-dimensional array with simulations along
#'     the third dimension otherwise. Permutations carry an
#'     \code{admissibility} table with a reason for any draw outside the
#'     likelihood support. For a custom measurement model with no recognized
#'     family, support is not checked and \code{admissible} is \code{NA}.
#'   \item \code{anova()} returns a matrix of class \code{anova}, comparing
#'     two nested fits by log-likelihood, parameter count, likelihood-ratio
#'     statistic, and its reference-distribution p-value.
#'   \item \code{logLik()} returns a numeric scalar of class \code{logLik},
#'     with parameter-count (\code{df}) and focal-site-count (\code{nobs})
#'     attributes.
#'   \item \code{AIC()} returns \eqn{-2\ell + kK}, where \eqn{K} is the number
#'     of estimated parameters; the default \code{k = 2} gives Akaike's
#'     Information Criterion. Smaller values favor a fit when response and
#'     likelihood are comparable. \code{BIC()} uses the log of the number
#'     of focal sites as its penalty. With multiple models both functions
#'     return a data frame and verify a common response, likelihood, and graph
#'     domain. Nonconverged candidates have missing criteria in that table.
#'     For a single fit that did not converge in both optimizations,
#'     \code{AIC()} and \code{BIC()} warn that the value is not comparable
#'     with those of converged fits, and \code{logLik()} carries a
#'     \code{status} attribute that says so.
#'   \item \code{residuals()} returns a numeric matrix of observed minus
#'     fitted responses, centered on both site dimensions for
#'     covariance-response models.
#' }
#'
#' @seealso \code{\link{terradish}} for fitting, \code{\link{conductance}} for
#'   the fitted surface as a raster, \code{\link{plot.terradish}} for the six
#'   diagnostic plot types, \code{\link{aic_table}} for ranking a model set,
#'   and \code{\link{mlpe_response_change}} for putting an MLPE covariate
#'   association on the response scale.  See
#'   \code{vignette("v01-getting-started", package = "terradish")} for a walkthrough
#'   of reading these outputs and
#'   \code{vignette("v04-model-comparison", package = "terradish")} for
#'   \code{anova()} and \code{AIC()} in context.
#'
#' @family model fitting
#'
#' @examples
#' \donttest{
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude), terra::unwrap(melip.forestcover))
#' coords <- terra::unwrap(melip.coords)
#' names(covariates) <- c("altitude", "forestcover")
#' # Coarsened so the example runs quickly; name layers, then scale.
#' covariates <- scale_covariates(terra::aggregate(covariates, fact = 3,
#'                                                 na.rm = TRUE))
#' # Keep one site per raster cell (some melip sites share a cell).
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' Fst <- melip.Fst[keep, keep]
#' surface <- conductance_surface(covariates, coords[keep])
#'
#' fit <- terradish(Fst ~ altitude + forestcover, data = surface,
#'                  conductance_model = loglinear_conductance,
#'                  measurement_model = mlpe)
#'
#' fit                    # coefficients, log-likelihood, and AIC
#' summary(fit)           # adds standard errors, Wald tests, and the phi table
#'
#' # Conductance coefficients are on the LOG scale, so exponentiate for a
#' # multiplicative reading: exp(theta) is the change in conductance per
#' # one-unit (one standard deviation, here) increase in the covariate.
#' coef(fit)
#' exp(coef(fit))
#'
#' logLik(fit)            # carries a df attribute, so AIC()/BIC() work
#' AIC(fit)               # compare only fits using the same response and likelihood family
#' head(fitted(fit)[, 1:4])     # fitted genetic distances
#' head(residuals(fit)[, 1:4])  # observed minus fitted
#'
#' # A nested comparison: is the interaction worth its parameter?
#' fit_int <- terradish(Fst ~ altitude * forestcover, data = surface,
#'                      conductance_model = loglinear_conductance,
#'                      measurement_model = mlpe)
#' anova(fit, fit_int)
#' }
#'
#' @name terradish_methods
NULL

#' Legacy radish S3 methods
#'
#' Deprecated S3 methods retained for legacy objects that still dispatch on the
#' older \code{"radish"} class names.
#'
#' @param x A fitted legacy \code{radish} object.
#' @param object,alternative Fitted legacy \code{radish} objects.
#' @param digits Number of digits to print.
#' @param signif.stars Should significance stars be printed in coefficient
#'   tables?
#' @param type Type of fitted values to return.
#' @param nsim Number of simulated response matrices to generate.
#' @param seed Optional random seed used by \code{simulate()} and by the
#'   spline peak draws of \code{summary()}.
#' @param k Penalty multiplier supplied to \code{AIC()}.
#' @param method Simulation method.
#' @param conf.level Confidence level for nuisance-parameter confidence
#'   intervals reported by \code{summary()}. These intervals are conditional on
#'   the fitted conductance surface.
#' @param ... Additional arguments passed through to generic methods.
#' @name legacy_radish_methods
#' @seealso \code{\link{radish_compatibility}}
#' @return
#' \itemize{
#'   \item \code{print()} returns its input invisibly after printing it.
#'   \item \code{summary()} returns a list of class \code{summary.terradish}
#'     and \code{summary.radish}, containing conductance and nuisance-parameter
#'     estimates, uncertainty tables, convergence diagnostics, log-likelihood,
#'     and model-comparison statistics. Conductance coefficients are on the
#'     log-conductance scale; nuisance-parameter uncertainty is conditional on
#'     the fitted conductance surface.
#'   \item \code{coef()} returns a named numeric vector of fitted conductance
#'     coefficients, or an empty vector when they are unidentified.
#'   \item \code{fitted()} returns a numeric focal-site matrix of expected
#'     responses, resistance distances, or graph covariances, selected by
#'     \code{type}.
#'   \item \code{simulate()} returns a numeric response matrix for
#'     \code{nsim = 1}, or a three-dimensional array with simulations along
#'     the third dimension otherwise.
#'   \item \code{anova()} returns a matrix of class \code{anova}, comparing
#'     two nested fits by log-likelihood, parameter count, likelihood-ratio
#'     statistic, and its reference-distribution p-value.
#'   \item \code{logLik()} returns a numeric scalar of class \code{logLik},
#'     with parameter-count and focal-site-count attributes.
#'   \item \code{AIC()} returns a numeric scalar equal to
#'     \eqn{-2\ell + kK}, where \eqn{K} is the number of estimated parameters.
#'     Smaller values favor a fit when response and likelihood are comparable.
#'   \item \code{residuals()} returns a numeric matrix of observed minus
#'     fitted responses, centered for covariance-response models.
#' }
#' See \code{\link{terradish_methods}} for interpretation and comparison
#' requirements.
#' @keywords internal
NULL

#' @rdname legacy_radish_methods
#' @method print radish
#' @export
print.radish <- function(x, digits = max(3L, getOption("digits") - 3L), ...)
{
  cat("Conductance surface estimated by maximum likelihood\n")
  cat("Call:   ", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  if (!.no_structure_boundary(x$fit) && !is.null(x$mle$theta))
  {
    cat("Coefficients:\n")
    print.default(format(x$mle$theta, digits = digits), print.gap = 2L, quote = FALSE)
  }
  else
  {
    cat("No coefficients\n")
  }
  cat("\n")
  cat("Loglikelihood:", x$loglik, paste0("(", x$df), "degrees freedom)   AIC:", x$aic, "\n")
  if (!is.null(x$convergence))
    cat("Convergence:", x$convergence$message, "| projected gradient:",
        format(x$convergence$max_abs_projected_gradient, digits = 3), "\n")
  cat("Final measurement optimization code:",
      .measurement_code_text(x$fit$subproblem$convergence), "\n")
  if (!is.null(x$starts))
    cat(.terradish_starts_text(x$starts), "\n")
  invisible(x)
}

# Fits from older versions lack the measurement code; say so instead of
# leaving the outer convergence message to stand for the whole fit.
.measurement_code_text <- function(code)
{
  if (is.null(code)) "not recorded (refit to verify convergence)" else code
}

#' @rdname legacy_radish_methods
#' @method summary radish
#' @export
summary.radish <- function(object, conf.level = 0.95, seed = NULL, ...)
{
  x <- object
  .confidence_level(conf.level, "conf.level")
  no_coef <- .no_structure_boundary(x$fit) || is.null(x$mle$theta)
  vcov <- .terradish_conductance_vcov(x)
  if (!no_coef)
  {
    se <- sqrt(diag(vcov))
    z <- x$mle$theta / se
    ztable <- cbind("Estimate" = x$mle$theta, "Std. Error" = se,
                    "z value" = z, "Pr(>|z|)" = 2 * pnorm(abs(z), lower.tail = FALSE))
    vcor <- if (all(is.finite(vcov))) cov2cor(vcov) else vcov
  }

  out <- list(boundary      = x$fit$boundary,
              no_structure_boundary = .no_structure_boundary(x$fit),
              convergence   = x$convergence,
              nuisance_convergence = x$fit$subproblem$convergence,
              inference     = list(conductance = attr(vcov, "status", exact = TRUE),
                                   converged = .terradish_fit_converged(x)),
              phi           = x$fit$phi[,1],
              phi_table     = NULL,
              phi_vcov      = NULL,
              ztable        = if (no_coef) NULL else ztable,
              vcor          = if (no_coef) NULL else vcor,
              vcov          = if (no_coef) NULL else vcov,
              gradnorm      = if (no_coef) NA else sqrt(sum(x$mle$gradient^2)),
              loglik        = x$loglik,
              df            = x$df,
              aic           = x$aic,
              fcalls        = x$cost["function_calls"],
              iters         = x$cost["newton_steps"],
              diagnostics   = x$diagnostics,
              call          = x$call,
              dim           = x$dim
              )

  phi_summary <- .conditional_phi_table(x$fit$phi[,1], x$fit$phi_hessian,
                                        conf.level = conf.level,
                                        omit = .nuisance_omitted(x))
  if (!is.null(phi_summary))
  {
    out$phi_table <- phi_summary$table
    out$phi_vcov <- phi_summary$vcov
    out$inference$nuisance <- phi_summary$status
    at_lambda <- rownames(out$phi_table) %in% .wishart_kernel_parameters(x) &
      out$phi_table[, 1] == 0
    out$phi_at_bound <- setNames(at_lambda, rownames(out$phi_table))
    if (isTRUE(x$fit$residual_variance_zero_limit) && "sigma" %in% rownames(out$phi_table)) {
      out$phi_table["sigma", 2:4] <- NA_real_
      sigma_index <- match("sigma", rownames(out$phi_table))
      out$phi_vcov[sigma_index, ] <- out$phi_vcov[, sigma_index] <- NA_real_
      out$phi_at_bound["sigma"] <- TRUE
      out$residual_variance_note <- "The residual variance is at its verified numerical zero limit. Sigma is its finite log-scale representation; no Wald uncertainty is reported for this coordinate."
    }
    if (any(at_lambda)) {
      out$phi_table[at_lambda, 3] <- NA_real_
      out$phi_table[at_lambda, 4] <- qnorm(conf.level) * out$phi_table[at_lambda, 2]
      out$phi_note <- "Zero kernel coefficients are at their lower bound; their upper limits are one-sided."
    }
    if (isTRUE(x$fit$rho_boundary)) {
      out$phi["rho"] <- 0
      out$phi_table["rho", ] <- c(0, NA_real_, NA_real_, NA_real_)
      out$rho_note <- "Shared-site correlation rho is reported at zero (internal logit below -8); no Wald uncertainty is reported. Degrees of freedom retain rho because it was estimated."
    }
  }

  info <- x$gaussian_scale_info
  if (!is.null(info) && !no_coef) {
    sigma_names <- intersect(paste0("sigma.", info$scale_vars), rownames(out$ztable))
    out$ztable[sigma_names, c("z value", "Pr(>|z|)")] <- NA_real_
    layers <- sub("^sigma\\.", "", sigma_names)
    sigma <- out$ztable[sigma_names, "Estimate"]
    low <- info$lower[layers]
    high <- info$upper[layers]
    out$sigma_table <- data.frame(layer = layers, estimate = unname(sigma),
      SE = unname(out$ztable[sigma_names, "Std. Error"]),
      lower_bound = unname(low), upper_bound = unname(high),
      near_bound = unname(abs(sigma - low) <= .01 * abs(low) |
                           abs(sigma - high) <= .01 * abs(high)))
  }
  out$ibe_ratio <- terradish_ibe_ratio(x)
  out$spline_monotonicity <- x$spline_monotonicity
  # Peak location and support over the focal-site range, with the defaults
  # of spline_peak_summary(). As there, a seed is set only when the user
  # supplies one, and the random-number state is never saved or restored
  # (CRAN policy). Slim fits and fits from older versions, which lack what it
  # needs, get a note instead.
  if (!is.null(x$spline_monotonicity) && !no_coef)
  {
    peak <- tryCatch(spline_peak_summary(x, seed = seed), error = function(e) e)
    if (inherits(peak, "error"))
      out$spline_peak_note <- paste("Spline peak summary unavailable:", conditionMessage(peak))
    else
      out$spline_peak <- peak
  }
  out$starts <- x$starts

  class(out) <- c("summary.terradish", "summary.radish")
  out
}

#' @rdname legacy_radish_methods
#' @method print summary.radish
#' @export
print.summary.radish <- function(x, digits = max(3L, getOption("digits") - 3L), signif.stars = getOption("show.signif.stars"), ...)
{
  cat("Conductance surface with", x$dim["vertices"], "vertices", 
      paste0("(", x$dim["focal"]), "focal) estimated by maximum likelihood\n")
  cat("Call:   ", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  cat("Loglikelihood:", x$loglik, paste0("(", x$df), "degrees freedom)\nAIC:", x$aic, "\n\n")
  cat("Number of function calls:", x$fcalls, "\n")
  cat("Number of optimization steps:", x$iters, "\n")
  if (!is.null(x$convergence))
    cat("Convergence:", x$convergence$message, "| projected gradient:",
        format(x$convergence$max_abs_projected_gradient, digits = 3), "\n")
  cat("Final measurement optimization code:",
      .measurement_code_text(x$nuisance_convergence), "\n")
  if (!is.null(x$starts))
    cat(.terradish_starts_text(x$starts), "\n")
  cat("Norm of gradient at MLE:", x$gradnorm, "\n\n")
  labels <- c(conductance = "Conductance uncertainty:", nuisance = "Nuisance uncertainty:")
  for (block in names(labels))
    if (!is.null(x$inference[[block]]))
      cat(labels[[block]], x$inference[[block]]$reason, "\n")
  if (!is.null(x$sigma_table)) {
    cat("Gaussian scales (map units; no Wald test against zero):\n")
    print(x$sigma_table, row.names = FALSE)
    cat("near_bound marks estimates within 1% of a bound.\n\n")
  }
  if (length(x$phi))
  {
    cat("Nuisance parameters")
    if (!is.null(x$phi_table))
      cat(" (conditional on fitted conductance surface; measurement-model scale)")
    cat(":\n")
    if (!is.null(x$phi_table))
      print.default(format(x$phi_table, digits = digits), print.gap = 2L, quote = FALSE)
    else
      print.default(format(x$phi, digits = digits), print.gap = 2L, quote = FALSE)
    cat("\n")
  }
  if (!is.null(x$phi_note)) cat(x$phi_note, "\n")
  if (!is.null(x$rho_note)) cat(x$rho_note, "\n")
  if (!is.null(x$residual_variance_note)) cat(x$residual_variance_note, "\n")
  if (nrow(x$ibe_ratio)) {
    cat("Resistance-distance equivalent of one unit of environmental difference:\n")
    print(x$ibe_ratio, row.names = FALSE)
    if (!is.null(attr(x$ibe_ratio, "note"))) cat(attr(x$ibe_ratio, "note"), "\n")
    ibe_status <- attr(x$ibe_ratio, "status", exact = TRUE)
    if (!is.null(ibe_status)) cat("Ratio uncertainty:", ibe_status$reason, "\n")
  }
  if (!is.null(x$spline_monotonicity)) {
    cat("Spline shape over focal-site covariate ranges:\n")
    print(x$spline_monotonicity, row.names = FALSE)
  }
  if (!is.null(x$spline_peak)) {
    cat("Spline peak over focal-site covariate ranges:\n")
    print(x$spline_peak[, c("term", "interior_peak", "peak_location",
                            "peak_draw_fraction", "peak_supported",
                            "peak_interval_lower", "peak_interval_upper")],
          row.names = FALSE, digits = digits)
    if (is.null(attr(x$spline_peak, "status")))
      cat("A supported peak is a unique interior maximum in the fitted curve and in at least",
          paste0(100 * attr(x$spline_peak, "level"), "%"),
          "of", x$spline_peak$n_draws[1L], "coefficient draws.\n")
    else
      cat("Peak draws unavailable:", attr(x$spline_peak, "status"), "\n")
    cat("A peak describes the fitted association, not a habitat optimum.\n\n")
  }
  if (!is.null(x$spline_peak_note)) cat(x$spline_peak_note, "\n\n")
  if (!x$no_structure_boundary && !is.null(x$ztable))
  {
    cat("Coefficients:\n")
    printCoefmat(x$ztable, digits = digits, signif.stars = signif.stars, na.print = "NA", ...)
    if (nrow(x$ztable) > 1)
    {
      cat("\n")
      cat("Correlation of Coefficients:\n")
      print(as.dist(x$vcor))
    }
  }
  else if (x$no_structure_boundary)
  {
    cat("Model fit is on boundary (e.g. no genetic structure), no meaningful coefficients\n")
  }
  else
  {
    cat("No coefficients\n")
  }
  invisible(x)
}

#' @rdname legacy_radish_methods
#' @method coef radish
#' @export
coef.radish <- function(object, ...)
{
  if (!is.null(object$mle$theta))
    return(object$mle$theta)
  else
    return(numeric())
}

#' @rdname legacy_radish_methods
#' @method fitted radish
#' @export
fitted.radish <- function(object, type = c("response", "distance", "covariance"), ...)
{
  type <- match.arg(type)
  raw <- if (type == "response") object$fit$fitted else object$fit$covariance
  if (is.null(raw))
    .terradish_unavailable("fitted()", "missing_fitted_values", "The fit lacks the requested fitted matrix.")
  value <- as.matrix(raw)
  if (type == "distance") value <- dist_from_cov(value)
  if (type == "response" && identical(.terradish_fit_comparison_contract(object)$likelihood_family,
                                      "gaussian_distance"))
    diag(value) <- 0
  ids <- object$fit$site_ids
  if (is.null(ids) && !is.null(object$fit$response))
    ids <- .matrix_site_ids(object$fit$response, "Response")
  if (!is.null(ids)) dimnames(value) <- list(ids, ids)
  value
}

#' @rdname legacy_radish_methods
#' @method simulate radish
#' @export
simulate.radish <- function(object, nsim = 1, seed = NULL, method = "permutation", ...)
{
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) ||
      nsim < 1L || nsim > .Machine$integer.max || nsim != as.integer(nsim))
    stop("nsim must be a positive integer.", call. = FALSE)
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c("permutation", "parametric"))
    stop("Choose one simulation method: permutation or parametric.", call. = FALSE)
  if (method == "permutation")
    .terradish_require_response(object, "Residual permutation")
  family <- .terradish_fit_comparison_contract(object)$likelihood_family
  # Permutation needs only the fitted mean and residuals; drawing from the
  # likelihood needs its family.
  if (is.null(family) && method == "parametric")
    .terradish_unavailable("simulate()", "unknown_measurement_family",
      paste("Parametric simulation requires a known measurement family.",
            "Use a built-in measurement model or set its `base_model` attribute",
            "to the corresponding built-in model."))
  mean_response <- fitted(object)
  n <- nrow(mean_response)
  ids <- rownames(mean_response)
  sims <- array(NA_real_, c(n, n, nsim), dimnames = list(ids, ids, NULL))
  if (!is.null(seed)) set.seed(seed)

  if (method == "permutation")
  {
    residual <- residuals(object)
    known <- !is.null(family)
    diagnostics <- data.frame(simulation = seq_len(nsim),
      admissible = if (known) TRUE else NA,
      reason = if (known) "" else "Support was not checked because the measurement family is unknown.")
    for (i in seq_len(nsim))
    {
      index <- sample.int(n)
      value <- mean_response + residual[index, index]
      sims[, , i] <- value
      if (!known) next
      check <- tryCatch({
        if (family == "wishart_covariance") .prepare_covariance_response(value)
        if (family == "generalized_wishart_distance") .prepare_gw_response(value)
        NULL
      }, error = identity)
      if (inherits(check, "error"))
      {
        diagnostics$admissible[i] <- FALSE
        diagnostics$reason[i] <- conditionMessage(check)
      }
    }
    if (any(!diagnostics$admissible, na.rm = TRUE))
      warning("Some permuted responses are outside the likelihood support. See the admissibility attribute.",
              call. = FALSE)
    if (nsim == 1L) sims <- sims[, , 1L]
    attr(sims, "admissibility") <- diagnostics
    return(sims)
  }

  if (family == "gaussian_distance")
  {
    phi <- object$fit$phi[, 1L]
    sd <- exp(-phi[["tau"]] / 2)
    rho <- if ("rho" %in% names(phi)) plogis(phi[["rho"]]) / 2 else 0
    pairs <- which(lower.tri(mean_response), arr.ind = TRUE)
    for (i in seq_len(nsim))
    {
      site <- rnorm(n)
      residual <- sd * (sqrt(1 - 2 * rho) * rnorm(nrow(pairs)) +
        sqrt(rho) * (site[pairs[, 1L]] + site[pairs[, 2L]]))
      value <- matrix(0, n, n)
      value[pairs] <- mean_response[pairs] + residual
      sims[, , i] <- value + t(value)
    }
  }
  else
  {
    L <- qr.Q(qr(stats::contr.helmert(n)))
    C <- crossprod(L, mean_response %*% L)
    distance <- family == "generalized_wishart_distance"
    if (distance) C <- -.5 * C
    nu <- .terradish_fit_comparison_contract(object)$nu
    plan <- .wishart_draw_plan(C, nu)
    for (i in seq_len(nsim))
    {
      value <- L %*% .wishart_draw(plan) %*% t(L)
      sims[, , i] <- if (distance) dist_from_cov(value) else value
    }
  }
  if (nsim == 1L) sims[, , 1L] else sims
}

#' @rdname legacy_radish_methods
#' @method anova radish
#' @export
anova.radish <- function(object, ..., alternative = NULL)
{
  dots <- list(...)
  if (length(dots) + as.integer(!is.null(alternative)) != 1L)
    stop("Supply exactly two fitted models for the likelihood-ratio test.", call. = FALSE)
  if (is.null(alternative))
    alternative <- if (length(dots)) dots[[1]] else
      stop("Supply a second fitted model.", call. = FALSE)
  stopifnot(inherits(object, c("terradish", "radish")) &&
            inherits(alternative, c("terradish", "radish")))
  if (!.terradish_fit_converged(object) || !.terradish_fit_converged(alternative))
    stop("Likelihood-ratio tests require converged outer and final nuisance optimizations for both fits; refit objects with missing diagnostics.",
         call. = FALSE)
  if (.no_structure_boundary(object$fit) || .no_structure_boundary(alternative$fit))
    stop("A no-structure boundary leaves conductance parameters unidentified; this likelihood-ratio test is unavailable.", call. = FALSE)

  contracts <- .terradish_assert_comparable_fits(
    list(object, alternative), purpose = "likelihood-ratio test"
  )
  # Nesting needs the same covariate values for shared terms, not only the same
  # domain that information criteria require, so compare the full graphs.
  if (is.null(contracts[[1]]$graph) || is.null(contracts[[2]]$graph) ||
      !identical(contracts[[1]]$graph, contracts[[2]]$graph))
    stop("Likelihood-ratio tests require both fits to use the same graph, including its ",
         "covariate values, so that the models are nested. Fit both to one graph.",
         call. = FALSE)
  model_names <- vapply(contracts,
                        function(x) if (is.null(x$measurement_model)) NA_character_ else x$measurement_model,
                        character(1))
  if (all(!is.na(model_names)) && length(unique(model_names)) > 1L)
    stop("Likelihood-ratio tests require the same measurement model; use information criteria or cross-validation for non-nested alternatives.",
         call. = FALSE)

  .terradish_require_submodels(object, "Likelihood-ratio nesting check")
  .terradish_require_submodels(alternative, "Likelihood-ratio nesting check")
  if (!is.function(object$submodels$f_factory) || !is.function(alternative$submodels$f_factory))
    .terradish_unavailable("Likelihood-ratio nesting check", "missing_factory",
      "Likelihood-ratio nesting checks require fits with retained model factories.")
  if (!identical(object$submodels$f_factory,
                 alternative$submodels$f_factory))
    stop("Likelihood-ratio tests require the same conductance-model factory; ",
         "different conductance parameterizations are not verified as nested.",
         call. = FALSE)

  if (object$df >= alternative$df)
  {
    full <- object
    reduced <- alternative
  } 
  else
  {
    full <- alternative
    reduced <- object
  }

  reduced_terms <- .canonical_formula_terms(reduced$formula)
  full_terms <- .canonical_formula_terms(full$formula)
  if (!all(reduced_terms %in% full_terms))
    stop("The reduced model's formula terms are not nested within the full model.",
         call. = FALSE)
  small <- reduced$comparison$measurement_columns
  large <- full$comparison$measurement_columns
  if (!all(colnames(small) %in% colnames(large)))
    stop("Measurement-model covariate sets are not nested.", call. = FALSE)
  for (name in colnames(small))
    if (!isTRUE(all.equal(unname(small[, name]), unname(large[, name]), tolerance = 0)))
      stop("Measurement-model covariate values differ for `", name, "`.", call. = FALSE)

  form_reduced <- paste("Null:", paste(reduced$formula, collapse = " "))
  form_full    <- paste("Alt:", paste(full$formula, collapse = " "))

  Chisq <- 2 * (full$loglik - reduced$loglik)
  Df    <- full$df - reduced$df
  if (!is.finite(Df) || Df <= 0)
    stop("The full model must add at least one estimated parameter for a likelihood-ratio test.",
         call. = FALSE)
  P     <- pchisq(Chisq, Df, lower.tail = FALSE)
  reference <- paste0("chi-square (", Df, " df)")
  added_lambda <- setdiff(.wishart_kernel_parameters(full),
                           .wishart_kernel_parameters(reduced))
  if (length(added_lambda)) {
    warning("The null kernel coefficients lie on their zero bounds.", call. = FALSE)
    if (length(added_lambda) != Df)
      stop("Test added kernel coefficients separately from other added parameters.", call. = FALSE)
    P <- .chibar_probability(max(Chisq, 0), length(added_lambda))
    reference <- paste0("chi-bar-square, binomial weights (", length(added_lambda),
      " kernels; exact for information-orthogonal kernels, approximate otherwise)")
  }
  if (Chisq < -1e-6)
    stop("The nested full model has lower likelihood; resolve optimization before testing.", call. = FALSE)
  Ll    <- c(reduced$loglik, full$loglik)
  Np    <- c(reduced$df, full$df)

  out <- cbind("logLik" = Ll, 
               "Df" = Np, 
               "ChiSq" = c(NA, Chisq), 
               "Df(ChiSq)" = c(NA, Df), 
               "Pr(>Chi)" = c(NA, P))
  rownames(out) <- c("Null", "Alt")

  attr(out, "heading") <- c(paste("Likelihood ratio test:", reference),
                           form_reduced, form_full)
  class(out) <- "anova"
  out
}

.canonical_formula_terms <- function(formula)
{
  factors <- attr(stats::terms(formula), "factors")
  if (is.null(factors) || length(factors) == 0L ||
      is.null(dim(factors)) || ncol(factors) == 0L)
    return(character())

  vapply(seq_len(ncol(factors)), function(i) {
    paste(sort(rownames(factors)[factors[, i] > 0]), collapse = ":")
  }, character(1))
}

#' @rdname legacy_radish_methods
#' @method logLik radish
#' @export
logLik.radish <- function(object, ...)
{
  # The stored value can carry a parameter name from the optimizer.
  val <- unname(object$loglik)
  attr(val, "df") <- object$df
  attr(val, "nobs") <- nobs.terradish(object)
  # Multistart audits read every attempt, so mark rather than warn here.
  if (!.terradish_fit_converged(object))
    val <- .with_result_status(val, "nonconverged_fit",
      "This fit did not converge in both optimizations, so its log-likelihood is not a maximum.")
  class(val) <- "logLik"
  val
}

#' @rdname legacy_radish_methods
#' @method AIC radish
#' @export
AIC.radish <- function(object, ..., k = 2)
{
  fits <- list(object, ...)
  if (length(fits) == 1L)
  {
    .warn_unconverged_value(object, "AIC")
    return(unname(-2 * object$loglik + k * object$df))
  }
  labels <- vapply(match.call(expand.dots = TRUE)[-1L], deparse1, character(1))
  .information_criterion(fits, labels, "AIC", k)
}

#' @rdname legacy_radish_methods
#' @method BIC radish
#' @export
BIC.radish <- function(object, ...)
{
  fits <- list(object, ...)
  k <- log(nobs.terradish(object))
  if (length(fits) == 1L)
  {
    .warn_unconverged_value(object, "BIC")
    return(unname(-2 * object$loglik + k * object$df))
  }
  labels <- vapply(match.call(expand.dots = TRUE)[-1L], deparse1, character(1))
  .information_criterion(fits, labels, "BIC", k)
}

# A single value has no table in which to mark a failed fit, so warn instead.
# Package code reads `fit$loglik` directly and never triggers this warning.
.warn_unconverged_value <- function(object, what)
{
  if (!.terradish_fit_converged(object))
    warning("This fit did not converge in both optimizations, so its ", what,
            " is not comparable with those of converged fits.", call. = FALSE)
  invisible(NULL)
}

.information_criterion <- function(fits, labels, criterion, k)
{
  if (!all(vapply(fits, inherits, logical(1), c("terradish", "radish"))))
    stop("Compare terradish fits with a common likelihood and response.", call. = FALSE)
  .terradish_assert_comparable_fits(fits, purpose = "information criterion")
  df <- vapply(fits, function(x) x$df, numeric(1))
  value <- vapply(fits, function(x) -2 * x$loglik, numeric(1)) + k * df
  eligible <- vapply(fits, .terradish_fit_converged, logical(1)) & is.finite(value)
  if (any(!eligible))
  {
    value[!eligible] <- NA_real_
    warning("Information criteria are unavailable for nonconverged candidates.", call. = FALSE)
  }
  out <- data.frame(df = df, value = value, row.names = make.unique(labels[seq_along(fits)]))
  names(out)[2L] <- criterion
  out
}

#' @rdname legacy_radish_methods
#' @method residuals radish
#' @export
residuals.radish <- function(object, ...)
{
  response <- .terradish_require_response(object, "residuals()")
  fit <- fitted(object)
  residual <- response - fit
  family <- .terradish_fit_comparison_contract(object)$likelihood_family
  if (identical(family, "wishart_covariance")) {
    H <- diag(nrow(residual)) - matrix(1 / nrow(residual), nrow(residual), nrow(residual))
    residual <- H %*% residual %*% H
  }
  if (isTRUE(family %in% c("gaussian_distance", "generalized_wishart_distance")))
    diag(residual) <- 0
  dimnames(residual) <- dimnames(fit)
  residual
}

#' @rdname terradish_methods
#' @method print terradish
#' @export
print.terradish <- print.radish

#' @rdname terradish_methods
#' @method summary terradish
#' @export
summary.terradish <- summary.radish

#' @rdname terradish_methods
#' @method print summary.terradish
#' @export
print.summary.terradish <- print.summary.radish

#' @rdname terradish_methods
#' @method coef terradish
#' @export
coef.terradish <- coef.radish

#' @rdname terradish_methods
#' @method fitted terradish
#' @export
fitted.terradish <- fitted.radish

#' @rdname terradish_methods
#' @method simulate terradish
#' @export
simulate.terradish <- simulate.radish

#' @rdname terradish_methods
#' @method anova terradish
#' @export
anova.terradish <- anova.radish

#' @rdname terradish_methods
#' @method logLik terradish
#' @export
logLik.terradish <- logLik.radish

#' @rdname terradish_methods
#' @method AIC terradish
#' @export
AIC.terradish <- AIC.radish

#' @rdname terradish_methods
#' @method BIC terradish
#' @export
BIC.terradish <- BIC.radish

#' @rdname terradish_methods
#' @method residuals terradish
#' @export
residuals.terradish <- residuals.radish

# Internal compatibility aliases retained for housekeeping-sized refactors.
.radish_amg_control_defaults <- .terradish_amg_control_defaults
.radish_solver_control_for_phase <- .terradish_solver_control_for_phase
.radish_landmark_control_defaults <- .terradish_landmark_control_defaults
.radish_measurement_model_name <- .terradish_measurement_model_name
.radish_landmark_subset <- .terradish_landmark_subset
.run_radish_optimizer <- .run_terradish_optimizer
