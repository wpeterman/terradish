#' Shrink a fitted model for storage
#'
#' Removes components that are useful for prediction or diagnostics but can
#' make a fitted \code{terradish} object expensive to serialize. The fitted
#' coefficients, likelihood, Hessian, fitted response, convergence diagnostics,
#' and approximation metadata are retained unless explicitly dropped.
#'
#' @param object A fitted \code{terradish} object.
#' @param drop Character vector naming optional components to remove. Supported
#'   values are \code{"submodels"}, \code{"response"}, and
#'   \code{"leverage"}. Dropping \code{"submodels"} removes the fitted
#'   conductance and measurement-model closures, which usually account for most
#'   of the serialized object size. Dropping \code{"response"} also removes the
#'   response copy stored in the comparison contract. Dropping
#'   \code{"leverage"} removes the leverage arrays and records the removal in
#'   \code{leverage$status}.
#'
#' @details
#' What a later operation needs decides which components you can drop:
#' \describe{
#'   \item{Retained estimates only}{\code{print()}, \code{summary()},
#'     \code{coef()}, \code{vcov()}, \code{confint()}, \code{logLik()},
#'     \code{AIC()}, \code{fitted()}, parametric \code{simulate()},
#'     \code{\link{gaussian_scale_summary}}, and the sigma plot. These work on
#'     any slim fit.}
#'   \item{The observed response}{\code{residuals()}, the fit and resistance
#'     plots, and residual permutation in \code{simulate()}. Dropping
#'     \code{"response"} disables them.}
#'   \item{A checksum of the response}{\code{\link{aic_table}}, and
#'     \code{AIC()} or \code{BIC()} with several fits, compare responses
#'     through a checksum that is kept when the response is dropped.}
#'   \item{The model closures}{\code{\link{conductance}}, the surface and
#'     marginal plots, and \code{\link{gaussian_scale_profile}}, which also
#'     needs the response. Dropping \code{"submodels"}, the default, disables
#'     them.}
#' }
#'
#' An operation that needs a removed component stops with a condition of
#' class \code{terradish_unavailable}. Some other limits use the same class,
#' such as conductance prediction for a fit without resistance structure.
#' The condition's \code{operation} element names the operation, and
#' \code{reason} gives a short code such as \code{"missing_submodels"}, so a
#' script can skip it with
#' \code{tryCatch(expr, terradish_unavailable = function(e) NULL)}.
#'
#' Slimming is irreversible. Retain the original fit, model formula, graph, and
#' response when later prediction, simulation, or refitting may be needed.
#'
#' @return A fitted \code{terradish} object with a \code{storage} element that
#'   records the removed components and the object's size before and after
#'   slimming.
#'
#' @seealso \code{\link{terradish}} (argument \code{slim}),
#'   \code{\link{terradish_inference}}
#'
#' @family solver settings
#'
#' @examples
#' \donttest{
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
#' fit <- terradish(Fst ~ altitude + forestcover, surface,
#'                  measurement_model = mlpe)
#' fit_slim <- slim_terradish(fit)
#' fit_slim$storage[c("bytes_before", "bytes_after")]
#' coef(fit_slim)     # estimates, summaries, and intervals still work
#' confint(fit_slim)
#' }
#'
#' @export
slim_terradish <- function(object,
                           drop = c("submodels", "leverage"))
{
  if (!inherits(object, c("terradish", "radish")))
    stop("`object` must be a fitted terradish model.", call. = FALSE)

  allowed <- c("submodels", "response", "leverage")
  drop <- unique(as.character(drop))
  unknown <- setdiff(drop, allowed)
  if (length(unknown))
    stop("Unknown component in `drop`: ", paste(unknown, collapse = ", "),
         call. = FALSE)

  before <- as.numeric(utils::object.size(object))
  if ("submodels" %in% drop)
    object$submodels <- NULL
  if ("leverage" %in% drop)
  {
    # Keep the reason, as fitted objects do for any absent leverage array.
    removed <- "Leverage was removed by slim_terradish()."
    object$leverage <- list(status = list(response = removed, predictor = removed))
  }
  if ("response" %in% drop)
  {
    if (is.null(object$comparison$observations_id) && !is.null(object$fit$response))
      object$comparison$observations_id <- .response_fingerprint(object$fit$response)
    object$response <- NULL
    object$fit$response <- NULL
    object$comparison$response <- NULL
  }

  object$storage <- list(
    slim = TRUE,
    dropped = union(object$storage$dropped, drop),
    bytes_before = before,
    bytes_after = NA_real_
  )
  object$storage$bytes_after <- as.numeric(utils::object.size(object))
  object
}

.terradish_has_submodels <- function(object)
{
  is.list(object$submodels) &&
    is.function(object$submodels$f) &&
    is.function(object$submodels$g)
}

.terradish_require_submodels <- function(object, operation)
{
  if (!.terradish_has_submodels(object))
    .terradish_unavailable(operation, "missing_submodels",
      paste0(operation, " requires model closures that were removed by slim_terradish(). ",
             "Use the unslimmed fit for this operation."))
  invisible(TRUE)
}

.terradish_unavailable <- function(operation, reason, message)
{
  stop(structure(list(message = message, call = NULL, operation = operation,
                      reason = reason),
                 class = c("terradish_unavailable", "error", "condition")))
}

.with_result_status <- function(value, code, reason)
{
  attr(value, "status") <- list(code = code, reason = reason)
  value
}

.terradish_require_response <- function(object, operation)
{
  response <- object$fit$response
  if (is.null(response))
    .terradish_unavailable(operation, "missing_response",
      paste0(operation, " requires the original response. Use a fit that retains its response matrix."))
  response
}
