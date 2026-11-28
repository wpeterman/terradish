.fixed_gaussian_factory <- function(factory, parameter, value) {
  force(factory); force(parameter); force(value)
  fixed <- function(formula, x) {
    model <- factory(formula, x)
    scale <- .conductance_model_parameter_scale(model)[parameter]
    for (name in c("default", "lower", "upper")) {
      values <- attr(model, name, exact = TRUE)
      values[parameter] <- value / scale
      attr(model, name) <- values
    }
    model
  }
  attributes(fixed) <- attributes(factory)
  fixed
}

#' Profile-likelihood interval for a Gaussian smoothing scale
#'
#' Fixes one scale at each grid value and reoptimizes all remaining conductance
#' and measurement parameters on the fitted graph.
#' @param fit An unslimmed Gaussian scale fit with its original model closures.
#' @param layer Name of the raster layer whose scale is profiled.
#' @param n Number of grid points across the fitted scale bounds, at least five.
#'   The fitted estimate is also included if it is not already on the grid.
#' @param level Confidence level between zero and one.
#' @return A list with layer, estimate, level, interval, grid, and fit. The grid
#'   contains scale values, profile log likelihoods, and refit counts. The returned fit stores
#'   the interval, so \code{confint(result$fit)} uses it at the matching level.
#' @details The interval is the connected likelihood-ratio support region
#'   containing the fitted estimate, using the one-degree-of-freedom chi-square
#'   cutoff. Grid crossings are refined by root finding. Increase \code{n} to
#'   check for additional support regions. Limits stop at the original bounds.
#'   At a boundary the usual chi-square calibration is an approximation.
#'
#'   Each profile point is refit with the constraints and solver controls
#'   saved in the fit (\code{fit$fit_settings}). Fits from earlier versions
#'   lack these settings and must be refit first. The factory keeps a portable
#'   copy of the raster, so a full fit can be profiled after it is saved and
#'   reloaded. A stalled refit is retried from its last coefficients or from a
#'   nearby converged profile point. Every point requires both conductance and
#'   final measurement-parameter convergence. If the retries fail, the
#'   function stops with a \code{terradish_unavailable} condition that reports
#'   the scale and fitting status. Profiles can be substantially slower than
#'   Wald intervals.
#' @seealso \code{\link{gaussian_scale_summary}},
#'   \code{\link{gaussian_smoothed_loglinear_conductance}},
#'   \code{\link{terradish_inference}}
#' @family spatial scale
#' @section Worked example:
#' See \code{vignette("v07-gaussian-scale-optimization", package = "terradish")}
#' for scale profiles, forest-effect plots, and interpretation in map units.
#' @examples
#' \donttest{
#' set.seed(24)
#' r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10,
#'                  ymin = 0, ymax = 10, crs = "EPSG:3857")
#' terra::values(r) <- rnorm(100)
#' names(r) <- "x"
#' graph <- conductance_surface(r, terra::xyFromCell(r, seq(3, 98, 5)),
#'                              directions = 4)
#' factory <- gaussian_smoothed_loglinear_conductance(graph,
#'   sigma_lower = 0.4, sigma_upper = 1.5)
#' response <- simulate_covariance_response(c(x = 0.7, sigma.x = 0.8),
#'   ~x, graph, conductance_model = factory, tau = 1, sigma = 0.1,
#'   nu = 10000, seed = 14)$covariance
#' fit <- terradish(response ~ x, graph, conductance_model = factory,
#'   measurement_model = wishart_covariance, nu = 10000, optimizer = "newton")
#' profile <- gaussian_scale_profile(fit, "x", n = 5)
#' profile$interval
#' confint(profile$fit)
#' # The stored profile interval replaces the matching scale Wald interval.
#' }
#' @export
gaussian_scale_profile <- function(fit, layer, n = 25, level = 0.95) {
  # Raise the unused-covariate warning once for this call, not once per
  # internal refit (see .unused_covariate_state).
  .unused_covariate_scope_open()
  on.exit(.unused_covariate_scope_close(), add = TRUE)
  .terradish_require_submodels(fit, "Gaussian scale profiling")
  if (!isTRUE(fit$convergence$code == 0) ||
      !isTRUE(fit$fit$subproblem$convergence == 0))
    stop("The fitted model must converge in both conductance and measurement parameters before profiling.",
         call. = FALSE)
  info <- fit$gaussian_scale_info
  if (length(layer) != 1L || is.null(info) || !layer %in% info$scale_vars)
    stop("`layer` must name an estimated Gaussian scale.", call. = FALSE)
  if (length(n) != 1L || !is.finite(n) || n < 5 || n != as.integer(n))
    stop("`n` must be an integer of at least five.", call. = FALSE)
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("`level` must be between zero and one.", call. = FALSE)
  factory <- fit$submodels$f_factory
  graph <- get0("surface", envir = environment(factory), inherits = FALSE)
  if (is.null(graph)) stop("The original Gaussian graph is unavailable; refit before profiling.", call. = FALSE)
  if (inherits(graph$stack, "PackedSpatRaster"))
  {
    graph$stack <- .as_spatraster(graph$stack)
    attr(graph$stack, "terradish_scale") <- get0(
      "scale_meta", envir = environment(factory), inherits = FALSE)
  }
  S <- .terradish_require_response(fit, "Gaussian scale profiling")
  settings <- fit$fit_settings
  if (is.null(settings))
    .terradish_unavailable("Gaussian scale profiling", "missing_fit_settings",
      "This fit lacks the settings needed to reproduce its profile. Refit it with the current package.")
  parameter <- paste0("sigma.", layer)
  estimate <- unname(coef(fit)[parameter])
  if (!is.finite(estimate)) stop("The scale is not identified in this fit.", call. = FALSE)
  lower_bound <- info$lower[[layer]]
  upper_bound <- info$upper[[layer]]
  if (lower_bound >= upper_bound)
    .terradish_unavailable("Gaussian scale profiling", "fixed_scale",
      "The selected smoothing scale is fixed by the fitted bounds.")
  grid <- exp(seq(log(lower_bound), log(upper_bound), length.out = n))
  values <- sort(unique(c(pmin(pmax(grid, lower_bound), upper_bound), estimate)))
  formula <- stats::as.formula(call("~", quote(S), fit$formula[[2L]]),
                              env = list2env(list(S = S), parent = environment(fit$formula)))
  cache <- new.env(parent = emptyenv())
  cache_key <- function(value) sprintf("%.17g", value)
  parent_theta <- coef(fit)
  # Each refit rebuilds the factory, which repeats the same bound warning.
  warned <- new.env(parent = emptyenv())
  warned$sigma_upper <- FALSE
  refit <- function(value, initial) {
    initial[parameter] <- value
    candidate <- tryCatch(withCallingHandlers(
      terradish(formula, data = graph,
        conductance_model = .fixed_gaussian_factory(factory, parameter, value),
        measurement_model = fit$submodels$g, nu = fit$comparison$nu,
        theta = initial, optimizer = settings$optimizer, leverage = FALSE,
        nonnegative = settings$nonnegative, control = settings$control,
        measurement_control = settings$measurement_control, curvature = settings$curvature,
        solver = settings$solver, solver_control = settings$solver_control,
        cores = settings$cores),
      warning = function(w) {
        message <- conditionMessage(w)
        # The final outcome below reports optimization failure if retries fail.
        if (startsWith(message, "Optimizer stalled:"))
          invokeRestart("muffleWarning")
        if (startsWith(message, "`sigma_upper` exceeds"))
        {
          if (warned$sigma_upper) invokeRestart("muffleWarning")
          warned$sigma_upper <- TRUE
        }
      }), error = identity)
    if (inherits(candidate, "error"))
      return(list(value = value, loglik = NA_real_, theta = NULL,
                  status = conditionMessage(candidate), refits = 1L))
    ok <- .terradish_fit_converged(candidate) && isTRUE(is.finite(candidate$loglik))
    list(value = value, loglik = if (ok) candidate$loglik else NA_real_,
      theta = if (inherits(candidate, "terradish")) coef(candidate),
      status = paste("conductance code", candidate$convergence$code,
        candidate$convergence$message, "and measurement code",
        candidate$fit$subproblem$convergence),
      refits = 1L)
  }
  first_refits <- function(value) {
    result <- refit(value, parent_theta)
    if (!is.finite(result$loglik) && length(result$theta) &&
        all(is.finite(result$theta))) {
      result <- refit(value, result$theta)
      result$refits <- 2L
    }
    result
  }
  # Evaluate each grid point before using nearby converged fits as starts.
  for (value in values)
    cache[[cache_key(value)]] <- first_refits(value)
  profile_loglik <- function(value) {
    key <- cache_key(value)
    result <- cache[[key]]
    if (is.null(result)) result <- first_refits(value)
    if (!is.finite(result$loglik)) {
      nearby <- Filter(function(x) is.finite(x$loglik), as.list(cache))
      distance <- vapply(nearby, function(x) abs(log(x$value / value)), numeric(1))
      for (index in utils::head(order(distance), 2L)) {
        trial <- refit(value, nearby[[index]]$theta)
        trial$refits <- result$refits + 1L
        result <- trial
        if (is.finite(result$loglik)) break
      }
    }
    if (!is.finite(result$loglik))
      .terradish_unavailable("Gaussian scale profiling", "profile_refit_failed",
        paste0("Profile optimization failed at scale ", format(value, digits = 12),
          " after ", result$refits, " refit(s). Last result had ", result$status, "."))
    cache[[key]] <- result
    result$loglik
  }
  ll <- vapply(values, profile_loglik, numeric(1))
  center <- match(estimate, values)
  if (abs(ll[center] - fit$loglik) > 1e-5 * max(1, abs(fit$loglik)))
    stop("The profile did not reproduce the fitted likelihood at its center. Refit before profiling.",
         call. = FALSE)
  if (max(ll) > fit$loglik + 1e-5 * max(1, abs(fit$loglik)))
    stop("A profile point improves the fitted optimum; refit before interpreting its interval.", call. = FALSE)
  support <- 2 * (fit$loglik - ll) - stats::qchisq(level, 1)
  left <- center
  right <- center
  while (left > 1L && support[left - 1L] <= 0) left <- left - 1L
  while (right < length(values) && support[right + 1L] <= 0) right <- right + 1L
  cutoff <- function(value) 2 * (fit$loglik - profile_loglik(value)) - stats::qchisq(level, 1)
  tolerance <- 1e-6 * diff(range(values))
  lower <- if (left == 1L) values[1L] else
    stats::uniroot(cutoff, values[c(left - 1L, left)], tol = tolerance)$root
  upper <- if (right == length(values)) utils::tail(values, 1L) else
    stats::uniroot(cutoff, values[c(right, right + 1L)], tol = tolerance)$root
  profile <- list(layer = layer, estimate = estimate, level = level,
    interval = c(lower = lower, upper = upper),
    grid = data.frame(sigma = values, logLik = ll,
      refits = vapply(values, function(value) cache[[cache_key(value)]]$refits,
                      integer(1))))
  fit$scale_profiles[[layer]] <- profile
  profile$fit <- fit
  profile
}
