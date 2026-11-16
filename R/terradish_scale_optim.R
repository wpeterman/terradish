.validate_scale_vector <- function(x, names, arg)
{
  if (is.null(x))
    return(NULL)
  x <- as.numeric(x)
  if (length(x) == 1L)
    x <- rep(x, length(names))
  if (length(x) != length(names))
    stop("`", arg, "` must have length 1 or match the number of raster layers")
  names(x) <- names
  x
}

.validate_scale_grid <- function(scale_grid, names)
{
  if (is.null(scale_grid))
    return(NULL)
  if (!is.list(scale_grid))
    stop("`scale_grid` must be a named list of numeric candidate values")
  if (is.null(names(scale_grid)))
    names(scale_grid) <- names
  if (!setequal(names(scale_grid), names))
    stop("`scale_grid` names must match the raster layer names")
  scale_grid <- scale_grid[names]
  lapply(scale_grid, function(x)
  {
    x <- sort(unique(as.numeric(x)))
    if (!length(x) || anyNA(x))
      stop("Each `scale_grid` entry must contain at least one finite numeric value")
    x
  })
}

.resolve_scale_fun <- function(scale_fun, scale_args = NULL)
{
  scale_args <- if (is.null(scale_args)) list() else as.list(scale_args)
  if (is.function(scale_fun))
    return(list(fun = scale_fun, args = scale_args, source = "user"))
  if (is.null(scale_fun)) scale_fun <- "terradish"
  scale_fun <- match.arg(scale_fun, c("terradish", "multiScaleR"))
  if (identical(scale_fun, "terradish")) {
    return(list(fun = function(r, scale) {
      if (length(scale) != 1L || !is.finite(scale) || scale <= 0)
        stop("Gaussian scale must be a positive distance in map units.")
      rc <- terra::rowColFromCell(r, seq_len(terra::ncell(r)))
      prep <- .gaussian_scale_prepare_layer(r, rc)
      terra::values(r) <- .gaussian_scale_layer_values(prep, scale,
                                                       standardize = FALSE)$value
      r
    }, args = scale_args, source = "terradish"))
  }

  kernel <- scale_args$kernel
  if (is.null(kernel))
    kernel <- "gaussian"
  scale_args$kernel <- NULL

  list(
    fun = function(r, scale, kernel = "gaussian", ...)
      multiScaleR::kernel_scale.raster(r, sigma = scale, kernel = kernel, ...),
    args = c(list(kernel = kernel), scale_args),
    source = "kernel_scale.raster"
  )
}

.scale_covariate_stack <- function(covariates, scales, scale_fun, scale_args = NULL)
{
  covariates <- .as_spatraster(covariates)
  stopifnot(length(scales) == nlyr(covariates))

  scaled <- lapply(seq_len(nlyr(covariates)), function(i)
  {
    out <- do.call(scale_fun, c(list(covariates[[i]], scale = scales[[i]]), scale_args))
    out <- .as_spatraster(out)
  if (nlyr(out) != 1L)
      stop("`scale_fun` must return a single-layer SpatRaster for each input layer")
    out
  })
  out <- do.call(c, scaled)
  names(out) <- names(covariates)
  out
}

.update_surface_covariates <- function(surface, covariates)
{
  covariates <- .as_spatraster(covariates)
  if (!all(names(covariates) == surface$covariates))
    stop("Scaled raster layer names must match `data$covariates`")

  xy <- surface$vertex_coordinates
  if (is.null(xy))
    stop("Surface does not retain `vertex_coordinates`, so covariates cannot be updated in place")

  cells <- cellFromXY(covariates[[1]], xy)
  if (anyNA(cells))
    stop("Scaled raster no longer matches the original graph extent")

  spdat <- values(covariates, dataframe = FALSE)
  x <- spdat[cells, , drop = FALSE]
  if (anyNA(x))
    stop("Scaled raster changed the missing-data pattern on active graph cells")

  is_factor <- vapply(seq_len(nlyr(covariates)),
                      function(i) is.factor(covariates[[i]]),
                      logical(1))
  x <- as.data.frame(x)
  if (any(is_factor))
  {
    factors <- names(covariates)[is_factor]
    for (i in factors)
    {
      lev <- .factor_levels(covariates[[i]])
      x[, i] <- factor(lev$labels[match(x[, i], lev$ids)])
    }
  }

  out <- surface
  out$x <- x
  out$covariates <- colnames(x)
  if (!is.null(surface$stack))
    out$stack <- covariates
  out
}

.evaluate_scale_candidate <- function(scales,
                                      formula,
                                      response_name,
                                      response_value,
                                      covariates,
                                      coords,
                                      directions,
                                      conductance_model,
                                      measurement_model,
                                      objective,
                                      theta,
                                      postprocess,
                                      scale_fun,
                                      scale_args,
                                      terradish_args,
                                      cache_env,
                                      eval_env)
{
  key <- paste(formatC(scales, digits = 8, format = "fg", flag = "#"), collapse = "|")
  if (exists(key, envir = cache_env, inherits = FALSE))
    return(get(key, envir = cache_env, inherits = FALSE))

  scaled_covariates <- .scale_covariate_stack(covariates, scales, scale_fun, scale_args)
  if (!is.null(postprocess))
    scaled_covariates <- postprocess(scaled_covariates)

  surface <- tryCatch(
    .update_surface_covariates(eval_env$base_surface, scaled_covariates),
    error = function(e) NULL
  )
  if (is.null(surface))
    surface <- conductance_surface(scaled_covariates, coords,
                                   directions = directions, saveStack = TRUE)

  fit <- tryCatch(
    suppressWarnings(
      local({
        assign(response_name, response_value, envir = environment())
        do.call(
          terradish,
          c(list(
            formula = formula,
            data = surface,
            conductance_model = conductance_model,
            measurement_model = measurement_model,
            theta = theta
          ), terradish_args)
        )
      })
    ),
    error = function(e) e
  )

  result <- if (inherits(fit, "error"))
  {
    list(
      scales = scales,
      score = Inf,
      fit = NULL,
      surface = surface,
      status = paste("ERROR:", conditionMessage(fit)),
      aic = NA_real_,
      loglik = NA_real_
    )
  }
  else
  {
    # Raster scales were estimated in the outer search and count in K.
    fit$df <- fit$df + length(scales)
    fit$aic <- -2 * fit$loglik + 2 * fit$df
    fit$outer_scale_parameters <- scales
    score <- switch(objective,
                    aic = fit$aic,
                    logLik = -fit$loglik)
    list(
      scales = scales,
      score = score,
      fit = fit,
      surface = surface,
      status = "OK",
      aic = fit$aic,
      loglik = fit$loglik
    )
  }

  assign(key, result, envir = cache_env)
  result
}

.scale_evaluations_table <- function(results)
{
  if (!length(results))
    return(data.frame())
  scales <- do.call(rbind, lapply(results, `[[`, "scales"))
  out <- data.frame(
    do.call(cbind, lapply(seq_len(ncol(scales)), function(i) scales[, i])),
    objective = vapply(results, `[[`, numeric(1), "score"),
    aic = vapply(results, `[[`, numeric(1), "aic"),
    loglik = vapply(results, `[[`, numeric(1), "loglik"),
    status = vapply(results, `[[`, character(1), "status"),
    stringsAsFactors = FALSE
  )
  names(out)[seq_len(ncol(scales))] <- colnames(scales)
  out
}

#' Search raster smoothing scales by refitting the model
#'
#' Performs an outer optimization over raster scale parameters by repeatedly
#' rescaling raster covariates, rebuilding or updating the conductance surface,
#' and refitting \code{\link{terradish}}.
#'
#' @param formula A terradish model formula.
#' @param covariates A \code{terra::SpatRaster} containing the raster layers
#'   whose smoothing scales will be optimized.
#' @param coords Focal coordinates passed to \code{\link{conductance_surface}}.
#' @param scales Optional starting values for the scale parameters. Required for
#'   \code{search = "coordinate"} unless \code{scale_grid} is supplied.
#' @param lower,upper Lower and upper bounds for each scale parameter, in
#'   map units for both built-in smoothing methods. The default uses the same
#'   normalized, truncated Gaussian as the joint scale model. A useful upper
#'   bound is one sixth of the smaller raster dimension times its cell width.
#'   Used to construct \code{scale_grid} when that is not
#'   supplied, and required for \code{search = "coordinate"}.
#' @param scale_grid Optional named list of candidate scale values for
#'   \code{search = "grid"}.
#' @param search One of \code{"coordinate"} or \code{"grid"}.
#' @param objective Objective used for the outer optimization:
#'   \code{"aic"} or \code{"logLik"}.
#' @param grid_points Number of equally spaced candidate scales per raster when
#'   \code{search = "grid"} and \code{scale_grid} is not supplied.
#' @param maxit Maximum number of outer coordinate-search iterations.
#' @param tol Convergence tolerance for coordinate search, measured as the
#'   maximum absolute change in the scale vector between iterations.
#' @param scale_fun Smoothing method: \code{"terradish"} (default) or
#'   \code{"multiScaleR"}. Both use map units, but their kernel constructions
#'   differ, so their fitted scales are not interchangeable. A custom function
#'   may instead accept a single-layer raster and a numeric \code{scale=}
#'   argument. \code{NULL} selects the default.
#' @param scale_args Optional named list passed to \code{scale_fun}.
#' @param postprocess Optional function applied to the full scaled raster stack
#'   before constructing the conductance surface. Defaults to
#'   \code{\link{scale_covariates}} so each scaled layer is re-standardized.
#'   Set to \code{NULL} to use the scaled rasters as returned by
#'   \code{scale_fun}.
#' @param directions Neighborhood definition passed to
#'   \code{\link{conductance_surface}}.
#' @param theta Optional starting values passed to \code{\link{terradish}} at
#'   each outer evaluation.
#' @param verbose Print outer-optimization progress?
#' @param ... Additional arguments passed to \code{\link{terradish}}.
#'
#' @details
#' This helper treats scale optimization as an outer problem around the usual
#' \code{\link{terradish}} fit, rather than as an inner Newton/BFGS parameter.
#' That makes it compatible with raster-scaling approaches such as
#' \code{multiScaleR::kernel_scale.raster()}, while keeping the terradish core
#' optimizer unchanged.
#' The selected values describe the transformation performed by
#' \code{scale_fun} in that function's units. They are tuning parameters for the
#' raster representation, not direct estimates of dispersal distance,
#' home-range size, organismal movement, or a causal ecological-process scale.
#' Report the search range and objective, and account for this outer selection
#' when describing model-selection uncertainty.
#' Each searched scale counts toward the parameter total used for information
#' criteria. Prefer the joint Gaussian model when its kernel matches the
#' scientific question; this outer search is a secondary option for other
#' kernels or an explicit scale grid. The default terradish kernel matches
#' the joint model, whereas multiScaleR uses a different construction even
#' when both scales are expressed in map units.
#'
#' Coordinate search updates one raster scale at a time using
#' \code{\link[stats]{optimize}} while holding the others fixed. Grid search
#' evaluates every combination in \code{scale_grid}. In both modes, failed
#' terradish fits receive an infinite outer objective and are retained in the
#' returned evaluation table.
#'
#' @return An object of class \code{"terradish_scale_optim"}, a list with:
#' \item{par}{The selected scale for each raster layer, in the units
#'   \code{scale_fun} uses (map units for both built-in methods).}
#' \item{value}{The outer objective at \code{par}.  Lower is better, whichever
#'   objective was used.}
#' \item{fit}{The fitted \code{terradish} model at \code{par}.  Read its
#'   conductance coefficients with \code{coef()} the same way as any other fit;
#'   they are on the log-conductance scale.}
#' \item{surface}{The conductance surface built from the rasters smoothed at
#'   \code{par}, ready to pass to \code{conductance()} or \code{plot()}.}
#' \item{evaluations}{A data frame with one row per candidate scale
#'   combination: the scale for each layer, the \code{objective} value,
#'   \code{aic}, \code{loglik}, and a \code{status} column that records
#'   \code{"OK"} or the error for candidates that failed to fit.  Inspect this
#'   to see how sharply the objective distinguishes the scales; a flat column
#'   means the objective does not identify a smoothing scale within the searched
#'   range.}
#' \item{search}{The search strategy used, \code{"grid"} or
#'   \code{"coordinate"}.}
#' \item{objective}{The name of the objective minimized, \code{"aic"} or
#'   \code{"logLik"}.}
#' \item{iterations, convergence}{Number of outer iterations, and \code{0} if
#'   the coordinate search converged (always \code{0} for a grid search).}
#'
#' @seealso \code{\link{gaussian_smoothed_loglinear_conductance}} for joint
#'   estimation of Gaussian scales, \code{\link{gaussian_scale_summary}},
#'   \code{\link{terradish}}
#'
#' @family spatial scale
#'
#' @examples
#' \donttest{
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' coords <- terra::unwrap(melip.coords)
#' # Name the layers. Do not scale them here: the default `postprocess`
#' # re-standardizes each layer after it is smoothed.
#' names(covariates) <- c("altitude", "forestcover")
#'
#' # Every candidate scale re-smooths the rasters and refits, so coarsen the
#' # grid for the example. Use the full resolution in a real analysis.
#' covariates <- terra::aggregate(covariates, fact = 3, na.rm = TRUE)
#'
#' # Keep one site per raster cell (some melip sites share a cell).
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' Fst <- melip.Fst[keep, keep]
#'
#' # Express the bounds in map units, using the coarsened cell width.
#' cell_width <- mean(terra::res(covariates))
#' # A 2-point grid over two layers is 4
#' # candidate fits; use a wider grid in practice.
#' fit_scale <- terradish_scale_optim(
#'   Fst ~ altitude + forestcover,
#'   covariates = covariates,
#'   coords = coords[keep],
#'   lower = cell_width,
#'   upper = 6 * cell_width,
#'   search = "grid",
#'   grid_points = 2,
#'   measurement_model = leastsquares,
#'   optimizer = "bfgs"
#' )
#' fit_scale$par          # selected smoothing scale per layer, in map units
#' fit_scale$value        # objective value there (lower is better)
#' fit_scale$objective    # which objective was minimized ("aic" by default)
#' fit_scale$evaluations  # every candidate tried, with its AIC and loglik
#' coef(fit_scale$fit)    # conductance coefficients at the selected scale
#' }
#'
#' @export
terradish_scale_optim <- function(formula,
                                  covariates,
                                  coords,
                                  scales = NULL,
                                  lower = NULL,
                                  upper = NULL,
                                  scale_grid = NULL,
                                  search = c("coordinate", "grid"),
                                  objective = c("aic", "logLik"),
                                  grid_points = 5L,
                                  maxit = 10L,
                                  tol = 0.1,
                                  scale_fun = "terradish",
                                  scale_args = NULL,
                                  postprocess = scale_covariates,
                                  directions = 8L,
                                  theta = NULL,
                                  verbose = FALSE,
                                  ...)
{
  # Raise the unused-covariate warning once for this call, not once per
  # internal refit (see .unused_covariate_state).
  .unused_covariate_scope_open()
  on.exit(.unused_covariate_scope_close(), add = TRUE)
  covariates <- .as_spatraster(covariates)
  search <- match.arg(search)
  objective <- match.arg(objective)
  terms_obj <- terms(formula)
  response_idx <- attr(terms_obj, "response")
  if (!response_idx)
    stop("`formula` must have a response matrix on the left-hand side")
  response_name <- all.vars(formula[[2]])
  if (length(response_name) != 1L)
    stop("The left-hand side of `formula` must be a single matrix object")
  response_env <- environment(formula)
  if (is.null(response_env))
    response_env <- parent.frame()
  response_value <- get(response_name, envir = response_env, inherits = TRUE)
  scale_names <- names(covariates)
  if (is.null(scale_names))
    stop("`covariates` must have named raster layers")

  scales <- .validate_scale_vector(scales, scale_names, "scales")
  lower <- .validate_scale_vector(lower, scale_names, "lower")
  upper <- .validate_scale_vector(upper, scale_names, "upper")
  scale_grid <- .validate_scale_grid(scale_grid, scale_names)
  grid_points <- as.integer(grid_points)[1]
  maxit <- as.integer(maxit)[1]
  stopifnot(!is.na(grid_points), grid_points >= 2L)
  stopifnot(!is.na(maxit), maxit >= 1L)
  stopifnot(is.numeric(tol), length(tol) == 1L, is.finite(tol), tol >= 0)

  if (identical(search, "coordinate"))
  {
    if (is.null(scales))
    {
      if (is.null(lower) || is.null(upper))
        stop("`scales`, or both `lower` and `upper`, are required for coordinate search")
      scales <- (lower + upper) / 2
    }
    if (is.null(lower) || is.null(upper))
      stop("`lower` and `upper` are required for coordinate search")
  }

  if (identical(search, "grid") && is.null(scale_grid))
  {
    if (is.null(lower) || is.null(upper))
      stop("Supply `scale_grid`, or both `lower` and `upper`, for grid search")
  scale_grid <- setNames(
      lapply(seq_along(scale_names), function(i)
        seq(lower[[i]], upper[[i]], length.out = grid_points)),
      scale_names
    )
  }

  resolved_scale_fun <- .resolve_scale_fun(scale_fun, scale_args)
  terradish_args <- list(...)
  conductance_model <- if (is.null(terradish_args$conductance_model))
    loglinear_conductance
  else
    terradish_args$conductance_model
  measurement_model <- if (is.null(terradish_args$measurement_model))
    mlpe
  else
    terradish_args$measurement_model
  terradish_args$conductance_model <- NULL
  terradish_args$measurement_model <- NULL
  terradish_args$theta <- NULL
  base_covariates <- if (!is.null(postprocess)) postprocess(covariates) else covariates
  base_surface <- conductance_surface(base_covariates, coords,
                                      directions = directions, saveStack = TRUE)
  cache_env <- new.env(parent = emptyenv())
  eval_env <- new.env(parent = emptyenv())
  eval_env$base_surface <- base_surface
  # Every evaluated candidate is appended here by evaluate_candidate().
  history <- new.env(parent = emptyenv())
  history$results <- list()

  evaluate_candidate <- function(scale_values)
  {
    scale_values <- .validate_scale_vector(scale_values, scale_names, "scale_values")
    result <- .evaluate_scale_candidate(
      scales = scale_values,
      formula = formula,
      response_name = response_name,
      response_value = response_value,
      covariates = covariates,
      coords = coords,
      directions = directions,
      conductance_model = conductance_model,
      measurement_model = measurement_model,
      objective = objective,
      theta = theta,
      postprocess = postprocess,
      scale_fun = resolved_scale_fun$fun,
      scale_args = resolved_scale_fun$args,
      terradish_args = terradish_args,
      cache_env = cache_env,
      eval_env = eval_env
    )
    history$results[[length(history$results) + 1L]] <- result
    if (isTRUE(verbose))
      message("scales: ",
              paste(sprintf("%s=%.3f", names(scale_values), scale_values),
                    collapse = ", "),
              " | objective: ", sprintf("%.4f", result$score),
              " | status: ", result$status)
    result
  }

  best <- NULL
  iter <- 0L
  converged <- FALSE

  if (identical(search, "grid"))
  {
    combos <- expand.grid(scale_grid, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    combos <- as.matrix(combos[, scale_names, drop = FALSE])
    for (i in seq_len(nrow(combos)))
    {
      result <- evaluate_candidate(combos[i, ])
      if (is.null(best) || result$score < best$score)
        best <- result
    }
    iter <- nrow(combos)
    converged <- TRUE
  }
  else
  {
    current <- scales
    best <- evaluate_candidate(current)
    for (iter_i in seq_len(maxit))
    {
      previous <- current
      for (j in seq_along(current))
      {
        fn_j <- function(x)
          evaluate_candidate(replace(current, j, x))$score
        opt_j <- optimize(fn_j,
                                 interval = c(lower[[j]], upper[[j]]))
        current[[j]] <- opt_j$minimum
      }
      candidate <- evaluate_candidate(current)
      if (candidate$score < best$score)
        best <- candidate
      iter <- iter_i
      if (max(abs(current - previous)) <= tol)
      {
        converged <- TRUE
        break
      }
    }
  }

  evaluations <- unique(.scale_evaluations_table(history$results))
  out <- list(
    call = match.call(),
    par = best$scales,
    value = best$score,
    fit = best$fit,
    surface = best$surface,
    evaluations = evaluations,
    search = search,
    objective = objective,
    scale_fun = resolved_scale_fun$source,
    iterations = iter,
    convergence = if (isTRUE(converged)) 0L else 1L
  )
  class(out) <- "terradish_scale_optim"
  out
}

#' Legacy terradish scale-optimization alias
#'
#' Deprecated compatibility wrapper retained for older code that still calls
#' \code{terra_radish_scale_optim()}. It signals a deprecation warning and
#' forwards its arguments unchanged.
#'
#' @param ... Arguments passed through the deprecated
#'   \code{terra_radish_scale_optim()} compatibility wrapper to
#'   \code{\link{terradish_scale_optim}}.
#' @seealso \code{\link{radish_compatibility}}
#' @name legacy_terra_radish_scale_optim
#' @inherit terradish_scale_optim return
#' @keywords internal
NULL

#' @rdname legacy_terra_radish_scale_optim
#' @export
terra_radish_scale_optim <- function(...)
{
  .terradish_deprecate("terra_radish_scale_optim", "terradish_scale_optim")
  .terradish_forward_call(match.call(), "terradish_scale_optim")
}
