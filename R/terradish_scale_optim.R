.validate_scale_vector <- function(x, names, arg)
{
  if (is.null(x))
    return(NULL)
  if (!is.numeric(x) || any(!is.finite(x)))
    stop(arg, " must contain only finite numeric values.", call. = FALSE)
  if (length(x) > 1L && !is.null(names(x)))
  {
    if (anyDuplicated(names(x)) || !setequal(names, names(x)))
      stop(arg, " names must match the raster layers.", call. = FALSE)
    x <- x[names]
  }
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
    if (!is.numeric(x) || !length(x) || any(!is.finite(x)))
      stop("Each scale grid entry must contain finite numeric values.", call. = FALSE)
    sort(unique(x))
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
  if (!identical(names(covariates), surface$covariates))
    stop("Scaled raster layer names must match the fitted graph.", call. = FALSE)
  if (!isTRUE(terra::compareGeom(surface$stack, covariates, stopOnError = FALSE)))
    stop("Scale candidates must keep the original raster geometry.", call. = FALSE)

  cells <- cellFromXY(covariates[[1L]], surface$vertex_coordinates)
  spdat <- values(covariates, dataframe = FALSE)
  x <- spdat[cells, , drop = FALSE]
  if (any(!is.finite(x)))
    stop("The candidate has missing or nonfinite values on active graph cells.", call. = FALSE)
  x <- .decode_raster_factors(as.data.frame(x), covariates)

  # Keep the original domain when smoothing fills previously masked cells.
  mask <- rep(NA_real_, ncell(covariates))
  mask[cells] <- 1
  template <- terra::setValues(terra::rast(covariates[[1L]]), mask)
  prepared <- terra::mask(covariates, template)
  names(prepared) <- surface$covariates
  attr(prepared, "terradish_scale") <- attr(covariates, "terradish_scale", exact = TRUE)

  out <- surface
  out$x <- x
  out$stack <- prepared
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

  evaluated <- tryCatch({
    scaled <- .scale_covariate_stack(covariates, scales, scale_fun, scale_args)
    if (!is.null(postprocess)) scaled <- postprocess(scaled)
    surface <- .update_surface_covariates(eval_env$base_surface, scaled)
    env <- list2env(setNames(list(response_value), response_name), parent = environment(formula))
    candidate_formula <- formula
    environment(candidate_formula) <- env
    fit <- suppressWarnings(do.call(terradish, c(list(
      formula = candidate_formula, data = surface,
      conductance_model = conductance_model, measurement_model = measurement_model,
      theta = theta), terradish_args)))
    list(fit = fit, surface = surface)
  }, error = identity)

  fit <- if (inherits(evaluated, "error")) evaluated else evaluated$fit
  surface <- if (!inherits(evaluated, "error")) evaluated$surface
  eligible <- !inherits(fit, "error") && .terradish_fit_converged(fit) &&
    is.finite(fit$loglik)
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
      score = if (eligible) score else Inf,
      fit = if (eligible) fit else NULL,
      surface = surface,
      status = if (eligible) "OK" else "NONCONVERGED: outer or final nuisance optimization failed",
      outer_convergence = fit$convergence$code,
      nuisance_convergence = fit$fit$subproblem$convergence,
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
    outer_convergence = vapply(results, function(x) if (is.null(x$outer_convergence))
      NA_integer_ else as.integer(x$outer_convergence), integer(1)),
    nuisance_convergence = vapply(results, function(x) if (is.null(x$nuisance_convergence))
      NA_integer_ else as.integer(x$nuisance_convergence), integer(1)),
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
#'   Each \code{lower} must be less than its \code{upper}. With the built-in
#'   methods, a coordinate search stops before it starts unless its starting
#'   scales and bounds are positive, and a nonpositive grid value fails as its
#'   own candidate.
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
#' Scale candidates retain the original graph geometry and its active cells.
#' The built-in smoothers require numeric raster layers. A custom smoother
#' must also keep the graph geometry and supply values for every active cell.
#' Candidates qualify for selection after both the final measurement and
#' conductance optimizations converge. Read the evaluation table if the
#' search returns no fit.
#'
#' \code{summary()} returns a list with \code{status}, \code{convergence},
#' \code{scales} (the selected \code{par}), \code{value}, and
#' \code{evaluations}. \code{print()} shows the status, the selected scales,
#' and the evaluation table, and returns its input invisibly.
#'
#' @return An object of class \code{"terradish_scale_optim"}, a list with:
#' \item{par}{The selected scale for each raster layer, in the units
#'   \code{scale_fun} uses (map units for both built-in methods). Missing when
#'   no candidate converged.}
#' \item{value}{The outer objective at \code{par}.  Lower is better, whichever
#'   objective was used. \code{Inf} when no candidate converged.}
#' \item{fit}{The fitted \code{terradish} model at \code{par}, or \code{NULL}
#'   when no candidate converged.  Read its conductance coefficients with
#'   \code{coef()} the same way as any other fit; they are on the
#'   log-conductance scale.}
#' \item{surface}{The conductance surface built from the rasters smoothed at
#'   \code{par}, ready to pass to \code{conductance()} or \code{plot()}, or
#'   \code{NULL} when no candidate converged.}
#' \item{evaluations}{A data frame with one row per candidate scale
#'   combination: the scale for each layer, the \code{objective} value,
#'   \code{aic}, \code{loglik}, the \code{outer_convergence} and
#'   \code{nuisance_convergence} codes, and \code{status}. The status is
#'   \code{"OK"} for a candidate that converged in both optimizations, a
#'   message beginning \code{"NONCONVERGED"} for one that did not, or a
#'   message beginning \code{"ERROR"} for one that failed to fit. Only
#'   \code{"OK"} candidates can be selected, and the others have an infinite
#'   \code{objective}.  Inspect this table to see how sharply the objective
#'   distinguishes the scales; a flat column means the objective does not
#'   identify a smoothing scale within the searched range.}
#' \item{search}{The search strategy used, \code{"grid"} or
#'   \code{"coordinate"}.}
#' \item{objective}{The name of the objective minimized, \code{"aic"} or
#'   \code{"logLik"}.}
#' \item{iterations, convergence}{Number of outer iterations (candidates, for
#'   a grid search) and a code: \code{0} when the search finished with an
#'   eligible fit, \code{1} when the coordinate search reached \code{maxit}
#'   with an eligible fit, and \code{2} when no candidate converged.}
#' \item{status}{A sentence describing that outcome.}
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
  response_value <- .terradish_response(formula, parent.frame())
  response_name <- "terradish_scale_response"
  formula <- stats::as.formula(call("~", as.name(response_name), formula[[3L]]),
                               env = environment(formula))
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
  if (resolved_scale_fun$source != "user")
  {
    .validate_multiscale_covariates(covariates, caller = "Built-in scale search")
    # Built-in smoothers need positive distances. A coordinate search over
    # bounds that allow nonpositive scales would wander over candidates that
    # can only fail, so check it now. A grid reports each failed value itself.
    if (identical(search, "coordinate") && any(c(scales, lower, upper) <= 0))
      stop("Built-in smoothing scales must be positive distances in map units.",
           call. = FALSE)
  }
  if (!is.null(lower) && !is.null(upper) && any(lower >= upper))
    stop("Each `lower` scale must be less than its `upper` scale.", call. = FALSE)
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
        fn_j <- function(x) {
          value <- evaluate_candidate(replace(current, j, x))$score
          if (is.finite(value)) value else .Machine$double.xmax^.25
        }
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

  # Select among every evaluated candidate, including those that the
  # coordinate search tried inside a sweep, not only the end of each sweep.
  scores <- vapply(history$results, `[[`, numeric(1), "score")
  if (length(scores) && any(is.finite(scores)))
    best <- history$results[[which.min(scores)]]
  evaluations <- unique(.scale_evaluations_table(history$results))
  out <- list(
    call = match.call(),
    par = if (is.finite(best$score)) best$scales else setNames(rep(NA_real_, length(scale_names)), scale_names),
    value = best$score,
    fit = best$fit,
    surface = if (is.finite(best$score)) best$surface,
    evaluations = evaluations,
    search = search,
    objective = objective,
    scale_fun = resolved_scale_fun$source,
    iterations = iter,
    convergence = if (!is.finite(best$score)) 2L else if (isTRUE(converged)) 0L else 1L,
    status = if (!is.finite(best$score)) "No scale candidate produced a converged fit."
      else if (converged) "Search completed with an eligible fit."
      else "The search stopped at its iteration limit. The selected fit converged."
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

#' @rdname terradish_scale_optim
#' @param object A result returned by terradish_scale_optim().
#' @param x A scale search result to print.
#' @export
summary.terradish_scale_optim <- function(object, ...)
{
  list(status = object$status, convergence = object$convergence,
       scales = object$par, value = object$value, evaluations = object$evaluations)
}

#' @rdname terradish_scale_optim
#' @export
print.terradish_scale_optim <- function(x, ...)
{
  cat("Raster scale search. ", x$status, "\n", sep = "")
  if (!is.null(x$fit)) print(x$par)
  print(x$evaluations, row.names = FALSE, ...)
  invisible(x)
}
