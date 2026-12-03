#' Starting points behind a fit
#'
#' \code{terradish_starts()} returns the record of the starting points a fit
#' was run from. \code{terradish_start_sets()} builds a list of starting
#' points to pass to the \code{starts} argument of \code{\link{terradish}}.
#'
#' @param fit A fitted model from \code{\link{terradish}}.
#' @param formula A formula whose right side names the conductance terms, as
#'   in \code{\link{terradish}}. A left side is allowed and ignored.
#' @param data The \code{terradish_graph} the model will be fitted to.
#' @param conductance_model The conductance model factory the fit will use,
#'   for example \code{\link{loglinear_conductance}},
#'   \code{\link{smooth_loglinear_conductance}}, or a factory made by
#'   \code{\link{gaussian_smoothed_loglinear_conductance}}.
#' @param coefficients Optional named numeric vector of starting coefficients,
#'   one per raster covariate on the log-conductance scale, for example
#'   \code{c(forestcover = 0.2, altitude = -0.2)}. For a Gaussian scale model
#'   they become the coefficient values of every scale start. For any other
#'   model they define the linear predictor that the \code{linear_start} start
#'   reproduces.
#' @param scales For a model with free Gaussian scale parameters, a named
#'   list with one numeric vector per scale start, giving widths in map units
#'   for the free \code{sigma.<layer>} parameters in their order in
#'   \code{coef()}. Each vector must have at least as many values as there
#'   are free scales; extra values are dropped. Ignored for models without
#'   free scales.
#'
#' @details
#' A fit from one start can stop at a local optimum, especially for Gaussian
#' scale models, whose likelihood can have separate optima for narrow and broad
#' smoothing widths. Fitting from several starts and comparing their log
#' likelihoods shows whether the reported optimum depends on where the
#' optimizer began. Pass the starts to \code{terradish(..., starts = )}; the
#' fit keeps the converged start with the highest log likelihood and records
#' every start.
#'
#' \code{terradish_start_sets()} always returns the model's default start
#' first, as a \code{NULL} element named \code{default}. It then adds:
#' \itemize{
#'   \item for a model with free Gaussian scales, one start per element of
#'     \code{scales}, with the free scales set to that element's widths and
#'     the coefficients set from \code{coefficients} when supplied;
#'   \item for any other model with \code{coefficients} supplied, a start
#'     named \code{linear_start}: the least-squares projection of the linear
#'     predictor \eqn{\sum_v b_v x_v} over all graph cells onto the model's
#'     coefficient columns. For a log-linear model this returns
#'     \code{coefficients} itself; for a spline model it gives the spline
#'     coefficients closest to a straight-line response.
#' }
#' The coefficient values and widths are choices, not estimates, and widths
#' in map units only make sense for the landscape at hand. Starts that pair a
#' narrow width for one layer with a broad width for another, and the
#' reverse, approach the likelihood from different sides.
#'
#' @return
#' \code{terradish_starts()} returns a data frame with one row per start:
#'   \item{label}{The start's name: \code{"default"} or \code{"theta"} for a
#'     fit from one start, or the names of \code{starts}.}
#'   \item{convergence, nuisance_convergence}{Codes of the conductance and
#'     nuisance optimizations (0 means converged; \code{NA} when the start
#'     failed).}
#'   \item{loglik}{Maximized log likelihood.}
#'   \item{max_abs_projected_gradient}{Largest absolute projected gradient at
#'     the end of the conductance optimization.}
#'   \item{seconds}{Elapsed time for the start.}
#'   \item{error}{The error message for a start that failed, otherwise
#'     \code{""}.}
#'   \item{selected}{\code{TRUE} for the start the fit reports.}
#'
#' \code{terradish_start_sets()} returns a named list of starts. Each element
#'   is \code{NULL} (the model default) or a named numeric vector on the scale
#'   reported by \code{coef()}.
#'
#' @seealso \code{\link{terradish}} and its \code{starts} argument.
#'
#' @family model fitting
#'
#' @examples
#' \donttest{
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' names(covariates) <- c("altitude", "forestcover")
#' covariates <- scale_covariates(covariates)
#' coords <- terra::unwrap(melip.coords)
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' surface <- conductance_surface(covariates, coords[keep])
#' Fst <- melip.Fst[keep, keep]
#'
#' starts <- terradish_start_sets(~ forestcover + s(altitude, df = 3), surface,
#'   conductance_model = smooth_loglinear_conductance,
#'   coefficients = c(forestcover = 0.2, altitude = -0.2))
#' names(starts)
#'
#' fit <- terradish(Fst ~ forestcover + s(altitude, df = 3), data = surface,
#'                  conductance_model = smooth_loglinear_conductance,
#'                  measurement_model = mlpe, starts = starts)
#' terradish_starts(fit)
#' }
#' @name terradish_starts
NULL

#' @rdname terradish_starts
#' @export
terradish_starts <- function(fit)
{
  if (!inherits(fit, c("terradish", "radish")))
    stop("`fit` must be a fitted model from terradish().", call. = FALSE)
  if (is.null(fit$starts))
    .terradish_unavailable("terradish_starts()", "missing_start_record",
      "This fit was made before terradish recorded its starts; refit it to obtain the record.")
  fit$starts
}

#' @rdname terradish_starts
#' @export
terradish_start_sets <- function(formula, data,
                                 conductance_model = loglinear_conductance,
                                 coefficients = NULL, scales = NULL)
{
  formula <- .terradish_rhs(formula)
  if (!inherits(data, c("terradish_graph", "radish_graph")))
    stop("`data` must be a terradish_graph from conductance_surface().", call. = FALSE)
  if (!inherits(conductance_model, c("terradish_conductance_model_factory",
                                     "radish_conductance_model_factory")))
    stop("`conductance_model` must be a conductance model factory.", call. = FALSE)
  if (!length(attr(terms(formula), "term.labels")))
    stop("The formula has no conductance terms, so there is nothing to start.",
         call. = FALSE)
  if (!is.null(coefficients))
  {
    if (!is.numeric(coefficients) || !length(coefficients) || anyNA(coefficients) ||
        is.null(names(coefficients)) || any(!nzchar(names(coefficients))))
      stop("`coefficients` must be a named numeric vector with one value per covariate.",
           call. = FALSE)
    missing_layers <- setdiff(names(coefficients), colnames(data$x))
    if (length(missing_layers))
      stop("`coefficients` names layers that are not in `data`: ",
           paste(missing_layers, collapse = ", "), ".", call. = FALSE)
  }

  model <- .externalize_conductance_model(conductance_model(formula, data$x))
  default <- attr(model, "default", exact = TRUE)
  lower <- attr(model, "lower", exact = TRUE)
  upper <- attr(model, "upper", exact = TRUE)
  parameters <- names(default)
  scale_parameters <- grep("^sigma[.]", parameters, value = TRUE)
  free_scales <- scale_parameters[lower[scale_parameters] < upper[scale_parameters]]
  starts <- list(default = NULL)

  if (length(free_scales))
  {
    if (is.null(scales) || !is.list(scales) || !length(scales))
      stop("This model has free Gaussian scales (", paste(free_scales, collapse = ", "),
           "); supply `scales` as a named list of widths.", call. = FALSE)
    labels <- names(scales)
    if (is.null(labels)) labels <- rep("", length(scales))
    labels[!nzchar(labels)] <- paste0("scales_", which(!nzchar(labels)))
    for (k in seq_along(scales))
    {
      widths <- scales[[k]]
      if (!is.numeric(widths) || length(widths) < length(free_scales) || anyNA(widths))
        stop("Each element of `scales` needs at least ", length(free_scales),
             " width(s), one per free scale.", call. = FALSE)
      start <- default
      shared <- intersect(names(coefficients), parameters)
      start[shared] <- coefficients[shared]
      start[free_scales] <- widths[seq_along(free_scales)]
      if (any(start < lower | start > upper))
        stop("Start `", labels[k], "` lies outside the model's parameter bounds.",
             call. = FALSE)
      starts[[labels[k]]] <- start
    }
  }
  else if (!is.null(coefficients))
  {
    # Project the linear predictor sum_v b_v x_v onto the model's columns.
    evaluation <- model(default)
    X <- evaluation$df__dtheta_matrix / evaluation$conductance
    colnames(X) <- parameters
    beta <- setdiff(parameters, scale_parameters)
    target <- as.matrix(data$x[, names(coefficients), drop = FALSE]) %*% coefficients
    start <- default
    start[beta] <- as.numeric(qr.solve(X[, beta, drop = FALSE], target))
    if (any(start < lower | start > upper))
      stop("The linear start lies outside the model's parameter bounds.", call. = FALSE)
    starts$linear_start <- start
  }
  starts
}

# Check the `starts` argument of terradish(): a named list of NULL or
# numeric vectors.
.terradish_check_starts <- function(starts)
{
  if (!is.list(starts) || !length(starts))
    stop("`starts` must be a nonempty list of starting vectors, for example from terradish_start_sets().",
         call. = FALSE)
  labels <- names(starts)
  if (is.null(labels)) labels <- rep("", length(starts))
  labels[!nzchar(labels)] <- paste0("start_", which(!nzchar(labels)))
  if (anyDuplicated(labels))
    stop("The names of `starts` must be unique.", call. = FALSE)
  ok <- vapply(starts, function(z) is.null(z) || (is.numeric(z) && length(z) && !anyNA(z)),
               logical(1))
  if (!all(ok))
    stop("Each element of `starts` must be NULL (the model default) or a numeric vector: ",
         paste(labels[!ok], collapse = ", "), ".", call. = FALSE)
  names(starts) <- labels
  starts
}

# One row of the start record.
.terradish_start_row <- function(label, fit, seconds, error)
{
  code <- function(x) if (is.null(x)) NA_integer_ else as.integer(x)
  data.frame(
    label = label,
    convergence = if (is.null(fit)) NA_integer_ else code(fit$convergence$code),
    nuisance_convergence = if (is.null(fit)) NA_integer_ else code(fit$fit$subproblem$convergence),
    loglik = if (is.null(fit)) NA_real_ else as.numeric(fit$loglik),
    max_abs_projected_gradient = if (is.null(fit) || is.null(fit$convergence$max_abs_projected_gradient))
      NA_real_ else as.numeric(fit$convergence$max_abs_projected_gradient),
    seconds = as.numeric(seconds),
    error = error,
    selected = FALSE,
    stringsAsFactors = FALSE)
}

.terradish_start_converged <- function(starts)
{
  starts$convergence %in% 0L & starts$nuisance_convergence %in% 0L &
    is.finite(starts$loglik)
}

# Fit from each start, record every attempt, and return the selected fit:
# the converged start with the highest log likelihood, or, when none
# converged, the start with the highest log likelihood, with a warning.
.terradish_fit_from_starts <- function(starts, fit_from)
{
  fits <- vector("list", length(starts))
  rows <- vector("list", length(starts))
  for (k in seq_along(starts))
  {
    started <- proc.time()[["elapsed"]]
    result <- tryCatch(fit_from(starts[[k]]), error = function(e) e)
    seconds <- proc.time()[["elapsed"]] - started
    if (inherits(result, "error"))
      rows[[k]] <- .terradish_start_row(names(starts)[k], NULL, seconds,
                                        conditionMessage(result))
    else
    {
      fits[[k]] <- result
      rows[[k]] <- .terradish_start_row(names(starts)[k], result, seconds, "")
    }
  }
  record <- do.call(rbind, rows)
  converged <- .terradish_start_converged(record)
  usable <- !vapply(fits, is.null, logical(1)) & is.finite(record$loglik)
  pool <- which(if (any(converged)) converged else usable)
  if (!length(pool))
    stop("Every start failed. ",
         paste0(record$label, ": ", record$error, collapse = "; "), call. = FALSE)
  selected <- pool[which.max(record$loglik[pool])]
  record$selected <- seq_len(nrow(record)) == selected
  if (!any(converged))
    warning("No start converged in both the conductance and nuisance optimizations; ",
            "the fit reports the start with the highest log likelihood. ",
            "See terradish_starts().", call. = FALSE)
  out <- fits[[selected]]
  out$starts <- record
  out
}

# One line for print() and summary().
.terradish_starts_text <- function(starts)
{
  n <- nrow(starts)
  converged <- sum(.terradish_start_converged(starts))
  selected <- starts$label[starts$selected]
  paste0("Starts: ", n, " (", converged, " converged",
         if (n > 1L && length(selected)) paste0("; selected: ", selected[1L]), ")")
}
