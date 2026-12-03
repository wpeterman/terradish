.validate_multiscale_covariates <- function(covariates, caller = "Coarse-raster screening")
{
  covariates <- .as_spatraster(covariates)
  is_factor_layer <- vapply(seq_len(nlyr(covariates)),
                            function(i) is.factor(covariates[[i]]),
                            logical(1))
  if (any(is_factor_layer))
    stop(caller, " currently supports continuous rasters only")
  covariates
}

.aggregate_covariates <- function(covariates, factor, aggregate_fun = mean)
{
  factor <- as.integer(factor)[1]
  if (is.na(factor) || factor < 1L)
    stop("`factor` must be a positive integer")
  if (factor == 1L)
    return(covariates)
  aggregate(covariates, fact = factor, fun = aggregate_fun, na.rm = TRUE)
}

.normalize_coarse_raster_control <- function(control, data = NULL)
{
  control <- if (is.null(control)) list() else as.list(control)
  defaults <- list(
    factor = 2L,
    aggregate_fun = mean,
    directions = if (!is.null(data$directions)) data$directions else 8L,
    exact_refine = TRUE,
    refine_control = NULL
  )
  control <- modifyList(defaults, control)
  if (!isTRUE(control$exact_refine))
    stop("Unrefined approximations are not supported in the terradish core; available on the experimental branch.",
         call. = FALSE)
  control$factor <- sort(unique(as.integer(control$factor)), decreasing = TRUE)
  if (!length(control$factor) || anyNA(control$factor) || any(control$factor < 1L))
    stop("`approximation_control$factor` must contain positive integers")
  if (!is.function(control$aggregate_fun))
    stop("`approximation_control$aggregate_fun` must be a function")
  control$directions <- as.integer(control$directions)[1]
  if (is.na(control$directions) || !control$directions %in% c(4L, 8L))
    stop("`approximation_control$directions` must be 4 or 8")
  if (!is.null(control$refine_control) && !is.list(control$refine_control))
    stop("`approximation_control$refine_control` must be an optimizer control list")
  control
}

.coarse_raster_surface <- function(data, approximation_control = NULL)
{
  control <- .normalize_coarse_raster_control(approximation_control, data = data)
  coarse_factors <- control$factor[control$factor > 1L]
  if (!length(coarse_factors))
  {
    return(list(surface = data,
                stages = list(),
                control = control,
                used = FALSE,
                duplicate_demes = 0L,
                unique_demes = length(unique(data$demes)),
                full_vertices = nrow(data$x),
                coarse_vertices = nrow(data$x)))
  }

  if (is.null(data$stack))
    stop("`approximation = \"coarse_raster\"` requires `data` to retain its raster stack. Recreate it with `conductance_surface(..., saveStack = TRUE)`.",
         call. = FALSE)

  coords <- .deme_coordinates(data)
  if (is.null(coords))
    stop("Could not reconstruct focal coordinates from `data` for coarse-raster screening.",
         call. = FALSE)

  covariates <- .validate_multiscale_covariates(
    data$stack,
    caller = "`approximation = \"coarse_raster\"`"
  )
  stages <- lapply(coarse_factors, function(fact) {
    coarse_covariates <- .aggregate_covariates(covariates,
                                               factor = fact,
                                               aggregate_fun = control$aggregate_fun)
    coarse_surface <- conductance_surface(coarse_covariates,
                                          coords,
                                          directions = control$directions,
                                          saveStack = TRUE, site_ids = data$site_ids)
    list(
      factor = fact,
      surface = coarse_surface,
      duplicate_demes = length(coarse_surface$demes) - length(unique(coarse_surface$demes)),
      unique_demes = length(unique(coarse_surface$demes)),
      coarse_vertices = nrow(coarse_surface$x)
    )
  })
  names(stages) <- paste0("factor_", coarse_factors)

  list(surface = stages[[1L]]$surface,
       stages = stages,
       control = control,
       used = TRUE,
       duplicate_demes = vapply(stages, `[[`, integer(1), "duplicate_demes"),
       unique_demes = vapply(stages, `[[`, integer(1), "unique_demes"),
       full_vertices = nrow(data$x),
       coarse_vertices = vapply(stages, `[[`, integer(1), "coarse_vertices"))
}

# Internal worker helpers shared by serial and parallel paths.
.terradish_grid_worker <- function(idx, state)
{
  worker_formula <- state$model_formula
  conductance_model_local <- if (!is.null(state$conductance_model_factory))
    state$conductance_model_factory(worker_formula, state$data$x)
  else
    state$conductance_model
  out <- vector("list", length(idx))
  for (j in seq_along(idx))
  {
    i <- idx[j]
    out[[j]] <- tryCatch({
      alg_args <- list(f = conductance_model_local,
                       g = state$measurement_model,
                       s = state$data,
                       S = state$S,
                       theta = state$check_theta(c(state$theta[i, ]), state$bounds),
                       nu = state$nu,
                       gradient = FALSE,
                       hessian = FALSE,
                       partial = FALSE,
                       nonnegative = state$nonnegative)
      obj <- do.call(state$radish_algorithm, alg_args)
      list(i = i,
           loglik = -obj$objective,
           phi = obj$phi,
           nuisance = obj$subproblem$convergence,
           covariance = if (state$covariance) as.matrix(obj$covariance) else NULL)
    }, error = function(e) list(i = i, error = conditionMessage(e)))
  }
  out
}

.terradish_distance_worker <- function(idx, state)
{
  use_namespace_workers <- isTRUE(state$use_namespace_workers)
  # The main session evaluates the model and the serial path uses it as is.
  # Workers that load the installed package receive the same model, so formula
  # constants and caller objects need not exist there. Source-loaded
  # development workers rebuild it from the factory.
  setup <- tryCatch({
    conductance_model_factory <- state$conductance_model_factory
    if (!is.null(state$conductance_model_factory_name))
      conductance_model_factory <- if (use_namespace_workers)
        get(state$conductance_model_factory_name, envir = asNamespace("terradish"),
            inherits = FALSE)
      else
        get(state$conductance_model_factory_name, envir = globalenv(),
            mode = "function", inherits = TRUE)
    conductance_model_local <- if (isTRUE(state$worker_rebuild) &&
                                   !is.null(conductance_model_factory))
      conductance_model_factory(state$model_formula, state$data$x)
    else
      state$conductance_model
    NULL
  }, error = identity)
  # A worker that cannot start reports the reason for each of its candidates.
  if (inherits(setup, "error"))
    return(lapply(idx, function(i)
      list(i = i, error = paste("Worker setup failed:", conditionMessage(setup)))))
  out <- vector("list", length(idx))
  for (j in seq_along(idx))
  {
    i <- idx[j]
    out[[j]] <- tryCatch({
      obj <- state$radish_algorithm(f = conductance_model_local,
                                    g = state$leastsquares,
                                    s = state$data,
                                    S = diag(length(state$data$demes)),
                                    theta = state$check_theta(c(state$theta[i, ]), state$bounds),
                                    objective = FALSE,
                                    gradient = FALSE,
                                    hessian = FALSE,
                                    partial = FALSE,
                                    nonnegative = TRUE)
      cov_i <- as.matrix(obj$covariance)
      value <- if (state$covariance) cov_i else state$dist_from_cov(cov_i)
      # Extreme conductance can underflow every resistance distance to zero.
      if (!all(is.finite(value)) ||
          (!state$covariance && nrow(value) > 1L && all(value[upper.tri(value)] == 0)))
        stop("Conductance at this candidate is too extreme for usable resistance distances.",
             call. = FALSE)
      list(i = i, value = value)
    }, error = function(e) list(i = i, error = conditionMessage(e)))
  }
  out
}

.parallel_fun_name <- function(fun, candidates, namespace = "terradish")
{
  ns_env <- asNamespace(namespace)
  for (nm in candidates)
  {
    obj <- get0(nm, envir = ns_env, mode = "function", inherits = FALSE)
    if (!is.null(obj) &&
        identical(formals(fun), formals(obj)) &&
        identical(body(fun), body(obj)))
      return(nm)
  }
  NULL
}

.resolve_parallel_fun <- function(fun, fun_name, use_namespace_workers, namespace = "terradish")
{
  if (!is.null(fun_name))
  {
    if (use_namespace_workers)
      return(get(fun_name, envir = asNamespace(namespace), inherits = FALSE))
    return(get(fun_name, mode = "function", inherits = TRUE))
  }
  fun
}

# Can the parallel workers just attach the installed package, or do they have to
# source the R files (the devtools::load_all development case)?
#
# The test is whether this function is running from a real installed namespace.
# Do not probe the working directory: a maintainer sitting in the package source
# tree while using the *installed* package would then send workers down the
# source-the-files path, silently mixing two copies of the code. The same
# namespace test is used in `terradish_algorithm()` before it forks.
.use_namespace_workers <- function(namespace = "terradish")
{
  if (!(namespace %in% loadedNamespaces()))
    return(FALSE)

  # environmentName() on a namespace gives the bare package name, so compare
  # against `namespace`, not "namespace:<pkg>"
  env <- environment(.use_namespace_workers)
  if (!isNamespace(env) || !identical(environmentName(env), namespace))
    return(FALSE)

  # An installed package keeps a lazy-load stub at R/<pkgname>; a dev-loaded one
  # points at the source tree, whose R/ holds .R files instead.
  ns_path <- tryCatch(getNamespaceInfo(asNamespace(namespace), "path"),
                      error = function(e) NULL)
  if (is.null(ns_path))
    return(FALSE)

  !dir.exists(file.path(ns_path, "R")) ||
    file.exists(file.path(ns_path, "R", namespace))
}

# Read a named vector as one candidate and a data frame as a grid. An unnamed
# vector is ambiguous (one candidate or one value per candidate), so it stops.
.as_theta_grid <- function(theta)
{
  if (is.data.frame(theta)) theta <- as.matrix(theta)
  if (is.numeric(theta) && is.null(dim(theta)) && !is.null(names(theta)))
    theta <- matrix(theta, nrow = 1L, dimnames = list(NULL, names(theta)))
  if (!is.matrix(theta))
    stop("Supply `theta` as a numeric matrix with one row per candidate. ",
         "A named vector is read as one candidate.", call. = FALSE)
  theta
}

.validate_theta_grid <- function(theta, parameter_names)
{
  if (!is.matrix(theta) || !is.numeric(theta) || !nrow(theta) ||
      length(parameter_names) != ncol(theta))
    stop("Supply a numeric theta matrix with one column per conductance parameter.",
         call. = FALSE)

  theta_names <- colnames(theta)
  if (is.null(theta_names))
  {
    colnames(theta) <- parameter_names
    return(theta)
  }

  if (anyDuplicated(theta_names))
    stop("Theta column names must be unique.", call. = FALSE)
  if (!setequal(parameter_names, theta_names))
    stop("Theta column names must match the conductance-model parameters.", call. = FALSE)
  theta[, parameter_names, drop = FALSE]
}

.theta_input <- function(theta, model)
{
  if (!is.numeric(theta) || !is.null(dim(theta)) || any(!is.finite(theta)))
    stop("Theta must be a finite numeric vector.", call. = FALSE)
  grid <- matrix(theta, nrow = 1L, dimnames = list(NULL, names(theta)))
  named <- .validate_theta_grid(grid, names(attr(model, "default")))
  setNames(as.numeric(named), colnames(named))
}

.uniform_grid_theta <- function(theta)
{
  if (is.matrix(theta) && ncol(theta) == 0L)
    theta <- matrix(0, nrow(theta), 1L)
  if (!is.matrix(theta) || ncol(theta) != 1L ||
      !is.numeric(theta) || anyNA(theta) || any(theta != 0))
    stop("For uniform conductance (~1), specify one zero per grid row.",
         call. = FALSE)
  theta
}

.grid_theta_internal <- function(theta, model, theta_scale)
{
  if (theta_scale == "internal") return(theta)
  sweep(theta, 2L, .conductance_model_parameter_scale(model), "/")
}

.grid_theta_row <- function(theta, bounds)
{
  if (any(!is.finite(theta))) stop("Theta values must be finite.", call. = FALSE)
  if (any(theta < bounds$lower | theta > bounds$upper))
    stop("Theta values must lie within the conductance-model bounds.", call. = FALSE)
  theta
}

.grid_status <- function(results, n, profile = FALSE)
{
  status <- data.frame(status = rep("OK", n), reason = rep("", n))
  if (profile) status$nuisance_convergence <- rep(NA_integer_, n)
  for (res in results)
  {
    i <- res$i
    if (!is.null(res$error))
    {
      status$status[i] <- "ERROR"
      status$reason[i] <- res$error
    }
    else if (profile)
    {
      status$nuisance_convergence[i] <- res$nuisance
      if (!isTRUE(res$nuisance == 0L) || !is.finite(res$loglik))
      {
        status$status[i] <- "NONCONVERGED"
        status$reason[i] <- "Nuisance optimization did not produce a converged finite likelihood."
      }
    }
  }
  status
}

.terradish_grid_approximation <- function(data, S, approximation = "none",
                                          approximation_control = NULL, covariance = FALSE)
{
  match.arg(approximation, "none")
  list(data = data, S = S, info = list(type = "none", used = FALSE))
}

.terradish_grid_parallel_chunk <- function(idx, theta, model_formula, data,
                                           conductance_model_factory_name = NULL,
                                           conductance_model_factory = NULL,
                                           measurement_model_name = NULL,
                                           measurement_model = NULL,
                                           S, nu, nonnegative, covariance,
                                           use_namespace_workers, fitted_model = NULL,
                                           check_theta, bounds)
{
  resolve_fun <- function(fun, fun_name)
  {
    if (!is.null(fun_name))
    {
      if (use_namespace_workers)
        return(get(fun_name, envir = asNamespace("terradish"), inherits = FALSE))
      return(get(fun_name, envir = globalenv(), mode = "function", inherits = TRUE))
    }
    fun
  }
  setup <- tryCatch({
    conductance_model_factory <- resolve_fun(conductance_model_factory,
                                             conductance_model_factory_name)
    measurement_model <- resolve_fun(measurement_model,
                                     measurement_model_name)
    radish_algorithm <- if (use_namespace_workers)
      get("terradish_algorithm", envir = asNamespace("terradish"), inherits = FALSE)
    else
      get("terradish_algorithm", mode = "function", inherits = TRUE)
    conductance_model_local <- if (is.null(fitted_model))
      conductance_model_factory(model_formula, data$x) else fitted_model
    NULL
  }, error = identity)
  # A worker that cannot start reports the reason for each of its candidates.
  if (inherits(setup, "error"))
    return(lapply(idx, function(i)
      list(i = i, error = paste("Worker setup failed:", conditionMessage(setup)))))
  out <- vector("list", length(idx))
  for (j in seq_along(idx))
  {
    i <- idx[j]
    out[[j]] <- tryCatch({
      alg_args <- list(f = conductance_model_local,
                       g = measurement_model,
                       s = data,
                       S = S,
                       theta = check_theta(c(theta[i, ]), bounds),
                       nu = nu,
                       gradient = FALSE,
                       hessian = FALSE,
                       partial = FALSE,
                       nonnegative = nonnegative)
      obj <- do.call(radish_algorithm, alg_args)
      list(i = i,
           loglik = -obj$objective,
           phi = obj$phi,
           nuisance = obj$subproblem$convergence,
           covariance = if (covariance) as.matrix(obj$covariance) else NULL)
    }, error = function(e) list(i = i, error = conditionMessage(e)))
  }
  out
}

.terradish_grid_parallel_results <- function(theta, model_formula, data,
                                             conductance_model_factory, measurement_model,
                                             S, nu, nonnegative, covariance,
                                             cores,
                                             use_namespace_workers,
                                             worker_libpaths = .libPaths(),
                                             fitted_model = NULL, bounds)
{
  idx <- seq_len(nrow(theta))
  splits <- split(idx, cut(idx, breaks = min(as.integer(cores), length(idx)), labels = FALSE))
  cl <- makeCluster(length(splits))
  on.exit(stopCluster(cl), add = TRUE)

  conductance_model_factory_name <- .parallel_fun_name(
    conductance_model_factory,
    "loglinear_conductance"
  )
  measurement_model_name <- .parallel_fun_name(
    measurement_model,
    c("leastsquares", "mlpe", "generalized_wishart", "wishart_covariance")
  )

  if (use_namespace_workers)
  {
    clusterExport(cl, varlist = c("worker_libpaths"), envir = environment())
    clusterEvalQ(cl, {
      .libPaths(worker_libpaths)
      library(terradish)
      NULL
    })
  }
  else
  {
    worker_files <- c("R/backtracking.R", "R/hager_zhang.R", "R/newton_raphson.R",
                      "R/radish_conductance_model.R", "R/leastsquares.R",
                      "R/mlpe.R", "R/mlpe_profile.R",
                      "R/generalized_wishart.R", "R/wishart_covariance.R",
                      "R/wishart_profile.R",
                                            "R/input_contracts.R", "R/aic_table.R",
                      "R/check_distance_response.R", "R/radish_subproblem.R",
                      "R/radish_algorithm.R")
    worker_wd <- getwd()
    clusterExport(cl, varlist = c("worker_files", "worker_wd"), envir = environment())
    clusterEvalQ(cl, {
      # Resolve source paths without changing the worker's working directory.
      for (f in worker_files)
        source(file.path(worker_wd, f))
      NULL
    })
  }

  unlist(parLapply(
    cl, splits, .terradish_grid_parallel_chunk,
    theta = theta,
    model_formula = model_formula,
    data = data,
    conductance_model_factory_name = conductance_model_factory_name,
    conductance_model_factory = if (is.null(conductance_model_factory_name)) conductance_model_factory else NULL,
    measurement_model_name = measurement_model_name,
    measurement_model = if (is.null(measurement_model_name)) measurement_model else NULL,
    S = S,
    nu = nu,
    nonnegative = nonnegative,
    covariance = covariance,
    use_namespace_workers = use_namespace_workers,
    fitted_model = fitted_model,
    check_theta = .grid_theta_row,
    bounds = bounds
  ), recursive = FALSE)
}

.terradish_grid_serial_results <- function(idx, theta, model_formula, data,
                                           conductance_model_factory, measurement_model,
                                           S, nu, nonnegative, covariance)
{
  conductance_model_local <- conductance_model_factory(model_formula, data$x)
  bounds <- .conductance_model_bounds(conductance_model_local)
  out <- vector("list", length(idx))
  for (j in seq_along(idx))
  {
    i <- idx[j]
    out[[j]] <- tryCatch({
      alg_args <- list(f = conductance_model_local,
                       g = measurement_model,
                       s = data,
                       S = S,
                       theta = .grid_theta_row(c(theta[i, ]), bounds),
                       nu = nu,
                       gradient = FALSE,
                       hessian = FALSE,
                       partial = FALSE,
                       nonnegative = nonnegative)
      obj <- do.call(terradish_algorithm, alg_args)
      list(i = i,
           loglik = -obj$objective,
           phi = obj$phi,
           nuisance = obj$subproblem$convergence,
           covariance = if (covariance) as.matrix(obj$covariance) else NULL)
    }, error = function(e) list(i = i, error = conditionMessage(e)))
  }
  out
}

.terradish_grid_impl <- function(theta, model_formula, data, S,
                                 conductance_model_factory, measurement_model,
                                 nu, nonnegative, covariance, cores,
                                 approximation = "none",
                                 approximation_control = NULL,
                                 theta_scale = "external")
{
  .validate_conductance_graph(conductance_model_factory, data)
  conductance_model <- conductance_model_factory(model_formula, data$x)
  theta <- .validate_theta_grid(theta, names(attr(conductance_model, "default")))
  theta_internal <- .grid_theta_internal(theta, conductance_model, theta_scale)

  approx <- .terradish_grid_approximation(
    data = data,
    S = S,
    approximation = approximation,
    approximation_control = approximation_control,
    covariance = covariance
  )
  data_eval <- approx$data
  S_eval <- approx$S

  n <- nrow(S_eval)
  # Only the shape of the nuisance vector is needed. A deterministic,
  # positive definite matrix with varying pair distances supplies it.
  E_template <- diag(n) + tcrossprod(seq_len(n) / n)
  phi_template <- measurement_model(S = S_eval, E = E_template,
                                    nonnegative = nonnegative)$phi
  ll <- rep(NA_real_, nrow(theta))
  phi <- matrix(NA_real_, length(phi_template), nrow(theta),
                dimnames = list(names(phi_template), NULL))
  if (covariance)
    cv <- array(NA_real_, c(length(data_eval$demes), length(data_eval$demes), nrow(theta)),
                dimnames = list(data_eval$site_ids, data_eval$site_ids, NULL))

  idx <- seq_len(nrow(theta))
  if (as.integer(cores) <= 1L || nrow(theta) <= 1L)
  {
    results <- .terradish_grid_serial_results(
      idx = idx,
      theta = theta_internal,
      model_formula = model_formula,
      data = data_eval,
      conductance_model_factory = conductance_model_factory,
      measurement_model = measurement_model,
      S = S_eval,
      nu = nu,
      nonnegative = nonnegative,
      covariance = covariance
    )
  }
  else
  {
    use_namespace_workers <- .use_namespace_workers()
    results <- .terradish_grid_parallel_results(
      theta = theta_internal,
      model_formula = model_formula,
      data = data_eval,
      conductance_model_factory = conductance_model_factory,
      measurement_model = measurement_model,
      S = S_eval,
      nu = nu,
      nonnegative = nonnegative,
      covariance = covariance,
      cores = cores,
      use_namespace_workers = use_namespace_workers,
      worker_libpaths = .libPaths(),
      # Workers that load the installed package receive the model built here,
      # so formula constants and caller objects need not exist on them.
      fitted_model = if (use_namespace_workers ||
                         isTRUE(attr(conductance_model_factory, "requires_fixed_graph")))
        conductance_model else NULL,
      bounds = .conductance_model_bounds(conductance_model)
    )
  }

  for (res in results)
  {
    if (!is.null(res$error))
      next
    ll[res$i] <- res$loglik
    phi[, res$i] <- res$phi
    if (covariance)
      cv[, , res$i] <- res$covariance
  }
  status <- .grid_status(results, nrow(theta), profile = TRUE)
  if (any(status$status != "OK"))
    warning("Some grid candidates failed. See the status table for reasons.", call. = FALSE)

  df <- list(theta = data.frame(theta, check.names = FALSE),
             loglik = ll,
             phi = phi,
             covariance = if (!covariance) NULL else cv,
             approximation = approx$info,
             status = status)
  class(df) <- c("terradish_grid", "radish_grid")
  df
}

#' Profile likelihood on a grid of conductance parameters
#'
#' Calculates the profile likelihood of a parameterized conductance surface across
#' a grid of parameter values (that is, the nuisance parameters are optimized at
#' each point on the grid).
#'
#' @param theta A numeric matrix with one row per candidate and one column
#'   per conductance parameter, or a data frame of the same shape. Named
#'   columns are matched to the model, and a named vector is read as one
#'   candidate. A uniform model (\code{~1}) takes a column of zeros or zero
#'   columns.
#' @param theta_scale Units of \code{theta}. The default \code{"external"}
#'   uses the units reported by \code{coef()}, including map units for
#'   Gaussian sigma. Use \code{"internal"} for values in optimizer units.
#' @param formula A formula with the name of a response matrix compatible with
#'   the selected measurement model on the left-hand side, and covariates used
#'   to create \code{data} on the right-hand side.
#' @param data An object of class \code{terradish_graph} (see
#'   \code{\link{conductance_surface}})
#' @param conductance_model A function of class
#'   \code{terradish_conductance_model_factory} (see
#'   \code{\link{terradish_conductance_model_factory}})
#' @param measurement_model A function of class
#'   \code{terradish_measurement_model} (see
#'   \code{\link{terradish_measurement_model}})
#' @param nu Effective Wishart degrees of freedom passed to measurement models
#'   that require it. This is a user-supplied effective-information parameter;
#'   the marker count is a common working choice but not a validated effective
#'   value. Report sensitivity to plausible values; see
#'   \code{\link{wishart_covariance}}.
#' @param nonnegative Force regression-like \code{measurement_model} to have nonnegative slope?
#' @param conductance Retained for backward compatibility. Only
#'   \code{conductance = TRUE} is currently implemented.
#' @param covariance If \code{TRUE}, additionally return (a submatrix of) the generalized inverse of graph Laplacian across the grid
#' @param cores Number of worker processes to use. \code{1} evaluates the grid
#'   serially. Workers receive the conductance model built in your session,
#'   but a custom measurement model must not rely on objects in the global
#'   environment, because workers start in fresh R sessions.
#' @param approximation Only \code{"none"} is supported; every grid point
#'   uses the full graph and focal set.
#' @param approximation_control Reserved for compatibility; unused.
#'
#' @details Each candidate initializes its measurement optimizer independently,
#'   so serial and parallel grids give the same values. Read \code{status}
#'   before using a score, and a warning flags any candidate that is not
#'   \code{"OK"}. \code{summary()} returns a data frame with one row per
#'   candidate that binds \code{theta}, the \code{status} columns, and
#'   \code{loglik}. \code{print()} shows that table and returns its input
#'   invisibly.
#'
#' @return A list of class \code{c("terradish_grid", "radish_grid")}, with one
#'   entry per row of \code{theta}:
#'   \item{status}{Data frame with one row per candidate. Its \code{status}
#'     column is \code{"OK"}, \code{"NONCONVERGED"} when the nuisance
#'     optimization did not reach a converged, finite likelihood, or
#'     \code{"ERROR"}, and \code{reason} explains the last two.
#'     \code{nuisance_convergence} holds the final nuisance optimization code
#'     (0 means converged). An \code{"ERROR"} candidate has missing
#'     \code{loglik} and \code{phi}, and the values of a
#'     \code{"NONCONVERGED"} candidate are not profile maxima.}
#'   \item{theta}{Data frame of the evaluated conductance coefficients (log
#'     conductance per unit of each covariate).}
#'   \item{loglik}{Numeric vector of profile log-likelihoods, with nuisance
#'     parameters optimized at each grid point. Larger values indicate better
#'     fit, and differences between grid points are on the log-likelihood
#'     scale.}
#'   \item{phi}{Matrix of optimized nuisance parameters, one column per grid
#'     point, on the measurement model's internal scale.}
#'   \item{covariance}{When \code{covariance = TRUE}, a focal-site by
#'     focal-site by grid-point array of graph covariance (the generalized
#'     inverse of the graph Laplacian); otherwise \code{NULL}.}
#'   \item{approximation}{Record of the approximation setting (always
#'     \code{"none"}).}
#'
#' @seealso \code{\link{terradish}} for the optimizer and
#'   \code{\link{terradish_distance}} for resistance distances on the same
#'   kind of grid.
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
#' names(covariates) <- c("altitude", "forestcover")
#' # Coarsened so the example runs quickly; name layers, then scale.
#' covariates <- scale_covariates(terra::aggregate(covariates, fact = 3,
#'                                                 na.rm = TRUE))
#' # Keep one site per raster cell (some melip sites share a cell).
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' Fst <- melip.Fst[keep, keep]
#' surface <- conductance_surface(covariates, coords[keep])
#'
#' fit_mlpe <- terradish(Fst ~ altitude + forestcover, data = surface,
#'                       measurement_model = mlpe)
#'
#' theta <- as.matrix(expand.grid(forestcover = seq(-0.5, 0.5, length.out = 3),
#'                                altitude = seq(-0.5, 0.5, length.out = 3)))
#'
#' grid <- terradish_grid(theta, Fst ~ forestcover + altitude, surface,
#'                        measurement_model = mlpe)
#'
#' # Profile log-likelihood at each grid point; the maximum should lie near
#' # the fitted coefficients.
#' cbind(grid$theta, loglik = grid$loglik)
#' coef(fit_mlpe)
#' }
#' @export

terradish_grid <- function(theta,
                        formula, 
                        data,
                        conductance_model = loglinear_conductance, 
                        measurement_model = mlpe, 
                        nu = NULL, 
                        nonnegative = TRUE, 
                        conductance = TRUE,
                        covariance  = FALSE,
                        cores = 1L,
                        approximation = "none",
                        approximation_control = NULL,
                        theta_scale = c("external", "internal"))
{
  theta <- .as_theta_grid(theta)
  stopifnot(length(cores) == 1, is.numeric(cores), cores >= 1)
  if (!isTRUE(conductance))
    stop("`conductance = FALSE` is not currently supported.", call. = FALSE)
  approximation <- match.arg(approximation, "none")
  theta_scale <- match.arg(theta_scale)
  S <- .terradish_response(formula, parent.frame())
  S <- .validate_measurement_response(measurement_model, S, graph = data)
  model_formula <- .terradish_rhs(formula)
  if (!length(attr(terms(model_formula), "term.labels")))
  {
    theta <- .uniform_grid_theta(theta)
    conductance_model <- loglinear_conductance
  }
  .terradish_grid_impl(
    theta = theta,
    model_formula = model_formula,
    data = data,
    S = S,
    conductance_model_factory = conductance_model,
    measurement_model = measurement_model,
    nu = nu,
    nonnegative = nonnegative,
    covariance = covariance,
    cores = cores,
    approximation = approximation,
    approximation_control = approximation_control,
    theta_scale = theta_scale
  )
}

#' Legacy radish grid wrapper
#'
#' Deprecated compatibility wrapper retained for older code that still calls
#' \code{radish_grid()}.
#'
#' @param ... Arguments passed through the deprecated \code{radish_grid()}
#'   compatibility wrapper to \code{\link{terradish_grid}}.
#' @name legacy_radish_grid_wrapper
#' @seealso \code{\link{radish_compatibility}}
#' @return A list of class \code{terradish_grid} (also inheriting
#'   \code{radish_grid}) containing the parameter grid \code{theta}, the
#'   maximized log-likelihood \code{loglik} and nuisance parameters \code{phi}
#'   at each grid row, and optionally the focal-site covariance array
#'   \code{covariance}. Larger log-likelihoods indicate better fit within the
#'   supplied grid. See \code{\link{terradish_grid}}.
#'   The \code{approximation} element records any coarse-raster screening and
#'   exact refinement used in the evaluation.
#' @keywords internal
NULL

#' @rdname legacy_radish_grid_wrapper
#' @export
radish_grid <- function(...)
{
  .terradish_deprecate("radish_grid", "terradish_grid")
  .terradish_forward_call(match.call(), "terradish_grid")
}

#' Resistance distances on a grid of conductance parameters
#'
#' Calculates resistance distances associated with a parameterized conductance surface across
#' a grid of parameter values.
#'
#' @param theta A numeric matrix with one row per candidate and one column
#'   per conductance parameter, or a data frame of the same shape. Named
#'   columns are matched to the model, and a named vector is read as one
#'   candidate. A uniform model (\code{~1}) takes a column of zeros or zero
#'   columns.
#' @param theta_scale Units of \code{theta}. The default \code{"external"}
#'   uses the units reported by \code{coef()}, including map units for
#'   Gaussian sigma. Use \code{"internal"} for values in optimizer units.
#' @param formula A formula whose right-hand side names the covariates used
#'   to create \code{data}. A left-hand side, if supplied, is not used, so a
#'   one-sided formula such as \code{~ forestcover + altitude} is sufficient.
#' @param data An object of class \code{terradish_graph} (see
#'   \code{\link{conductance_surface}})
#' @param conductance_model A function of class
#'   \code{terradish_conductance_model_factory} (see
#'   \code{\link{terradish_conductance_model_factory}})
#' @param conductance Retained for backward compatibility. Only
#'   \code{conductance = TRUE} is currently implemented.
#' @param covariance If \code{TRUE}, instead of a matrix of resistance distances, return the associated submatrix of the generalized inverse of graph Laplacian
#' @param cores Number of worker processes to use. \code{1} evaluates the grid
#'   serially. Workers receive the conductance model built in your session,
#'   but a custom measurement model must not rely on objects in the global
#'   environment, because workers start in fresh R sessions.
#'
#' @return A list of class \code{c("terradish_grid", "radish_grid")}, with
#'   \code{print()} and \code{summary()} methods as described in
#'   \code{\link{terradish_grid}}:
#'   \item{status}{Data frame with one row per candidate. Its \code{status}
#'     column is \code{"OK"} or \code{"ERROR"}, and \code{reason} gives the
#'     error message, such as conductance too extreme for usable resistance
#'     distances. An \code{"ERROR"} candidate has missing distances, and a
#'     warning flags it.}
#'   \item{theta}{Data frame of the evaluated conductance coefficients, one
#'     row per grid point.}
#'   \item{distance}{When \code{covariance = FALSE}, a focal-site by
#'     focal-site by grid-point array of resistance distances. Larger values
#'     mean greater graph resistance between two sites. Their units depend on
#'     the conductance scale, so compare them within a grid rather than as
#'     map distances.}
#'   \item{covariance}{When \code{covariance = TRUE}, the corresponding array
#'     of graph covariance (the generalized inverse of the graph Laplacian),
#'     returned in place of \code{distance}.}
#'
#' @seealso \code{\link{terradish_grid}}, \code{\link{terradish}}
#'
#' @family model fitting
#'
#' @examples
#' library(terra)
#'
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' coords <- terra::unwrap(melip.coords)[1:10]
#' names(covariates) <- c("altitude", "forestcover")
#' # Coarsened so the example runs quickly; name layers, then scale.
#' covariates <- scale_covariates(terra::aggregate(covariates, fact = 5,
#'                                                 na.rm = TRUE))
#' # Keep one site per raster cell.
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' surface <- conductance_surface(covariates, coords[keep])
#'
#' theta <- as.matrix(expand.grid(forestcover = seq(-0.5, 0.5, length.out = 3),
#'                                altitude = seq(-0.5, 0.5, length.out = 3)))
#'
#' distances <- terradish_distance(theta, ~ forestcover + altitude, surface)
#'
#' # Resistance distances under uniform conductance (all coefficients zero)
#' ibd <- which(theta[, 1] == 0 & theta[, 2] == 0)
#' round(distances$distance[, , ibd], 4)
#'
#' @export

terradish_distance <- function(theta,
                            formula, 
                            data,
                            conductance_model = loglinear_conductance, 
                            conductance = TRUE,
                            covariance  = FALSE,
                            cores = 1L,
                            theta_scale = c("external", "internal"))
{
  theta <- .as_theta_grid(theta)
  stopifnot(length(cores) == 1, is.numeric(cores), cores >= 1)
  if (!isTRUE(conductance))
    stop("`conductance = FALSE` is not currently supported.", call. = FALSE)
  theta_scale <- match.arg(theta_scale)
  formula <- .terradish_rhs(formula)
  if (!length(attr(terms(formula), "term.labels")))
  {
    theta <- .uniform_grid_theta(theta)
    conductance_model <- loglinear_conductance
  }
  conductance_model_factory <- conductance_model
  .validate_conductance_graph(conductance_model_factory, data)
  conductance_model <- conductance_model_factory(formula, data$x)
  theta <- .validate_theta_grid(theta, names(attr(conductance_model, "default")))
  theta_internal <- .grid_theta_internal(theta, conductance_model, theta_scale)
  force(theta)
  force(conductance_model)
  force(conductance_model_factory)
  force(data)

  cv <- array(NA_real_, c(length(data$demes), length(data$demes), nrow(theta)),
              dimnames = list(data$site_ids, data$site_ids, NULL))

  worker_state <- list(theta = theta_internal,
                       check_theta = .grid_theta_row,
                       bounds = .conductance_model_bounds(conductance_model),
                       conductance_model = conductance_model,
                       conductance_model_factory = if (!isTRUE(attr(conductance_model_factory,
                         "requires_fixed_graph"))) conductance_model_factory else NULL,
                       conductance_model_factory_name = .parallel_fun_name(
                         conductance_model_factory,
                         "loglinear_conductance"
                       ),
                       data = data,
                       covariance = covariance,
                       model_formula = formula,
                       radish_algorithm = terradish_algorithm,
                       leastsquares = leastsquares,
                       dist_from_cov = dist_from_cov)

  idx <- seq_len(nrow(theta))
  if (as.integer(cores) <= 1L || nrow(theta) <= 1L)
  {
    results <- .terradish_distance_worker(idx, worker_state)
  }
  else
  {
    splits <- split(idx, cut(idx, breaks = min(as.integer(cores), length(idx)), labels = FALSE))
    cl <- makeCluster(length(splits))
    on.exit(stopCluster(cl), add = TRUE)
    worker_libpaths <- .libPaths()
    use_namespace_workers <- .use_namespace_workers()
    worker_state$use_namespace_workers <- use_namespace_workers
    worker_state$worker_rebuild <- !use_namespace_workers
    if (use_namespace_workers)
    {
      clusterExport(cl, varlist = c("worker_libpaths"), envir = environment())
      clusterEvalQ(cl, {
        .libPaths(worker_libpaths)
        library(terradish)
        NULL
      })
    }
    else
    {
      worker_files <- c("R/backtracking.R", "R/hager_zhang.R", "R/newton_raphson.R",
                        "R/radish_conductance_model.R", "R/leastsquares.R",
                                              "R/input_contracts.R", "R/aic_table.R",
                      "R/check_distance_response.R", "R/radish_subproblem.R",
                      "R/radish_algorithm.R")
      worker_wd <- getwd()
      clusterExport(cl, varlist = c("worker_files", "worker_wd"), envir = environment())
      clusterEvalQ(cl, {
        # Resolve source paths without changing the worker's working directory.
        for (f in worker_files)
          source(file.path(worker_wd, f))
        NULL
      })
    }
    worker_state$radish_algorithm <- if (use_namespace_workers) get("terradish_algorithm", envir = asNamespace("terradish")) else terradish_algorithm
    results <- unlist(parLapply(cl, splits, .terradish_distance_worker, state = worker_state), recursive = FALSE)
  }

  for (res in results)
  {
    if (!is.null(res$error))
      next
    cv[, , res$i] <- res$value
  }

  status <- .grid_status(results, nrow(theta))
  if (any(status$status != "OK"))
    warning("Some distance candidates failed. See the status table for reasons.", call. = FALSE)
  df <- list(theta = data.frame(theta, check.names = FALSE), status = status)
  if (covariance) df$covariance <- cv else df$distance <- cv

  class(df) <- c("terradish_grid", "radish_grid")
  df
}

#' Legacy radish distance wrapper
#'
#' Deprecated compatibility wrapper retained for older code that still calls
#' \code{radish_distance()}.
#'
#' @param ... Arguments passed through the deprecated
#'   \code{radish_distance()} compatibility wrapper to
#'   \code{\link{terradish_distance}}.
#' @name legacy_radish_distance_wrapper
#' @seealso \code{\link{radish_compatibility}}
#' @return A list of class \code{terradish_grid} (also inheriting
#'   \code{radish_grid}) containing the parameter grid \code{theta} and either
#'   \code{distance}, an array of resistance distances, or \code{covariance},
#'   an array of graph covariances when \code{covariance = TRUE}. The first two
#'   array dimensions index focal sites; the third indexes parameter-grid rows.
#'   See \code{\link{terradish_distance}}.
#' @keywords internal
NULL

#' @rdname legacy_radish_distance_wrapper
#' @export
radish_distance <- function(...)
{
  .terradish_deprecate("radish_distance", "terradish_distance")
  .terradish_forward_call(match.call(), "terradish_distance")
}

# Internal compatibility aliases retained for housekeeping-sized refactors.
.radish_grid_worker <- .terradish_grid_worker
.radish_distance_worker <- .terradish_distance_worker
.radish_grid_approximation <- .terradish_grid_approximation
.radish_grid_parallel_chunk <- .terradish_grid_parallel_chunk
.radish_grid_parallel_results <- .terradish_grid_parallel_results
.radish_grid_serial_results <- .terradish_grid_serial_results
.radish_grid_impl <- .terradish_grid_impl

#' @rdname terradish_grid
#' @param object A result from terradish_grid() or terradish_distance().
#' @param x A grid result to print.
#' @param ... Unused.
#' @export
summary.terradish_grid <- function(object, ...)
{
  out <- cbind(object$theta, object$status)
  if (!is.null(object$loglik)) out$loglik <- object$loglik
  out
}

#' @rdname terradish_grid
#' @export
print.terradish_grid <- function(x, ...)
{
  cat(if (is.null(x$loglik)) "Resistance evaluation grid\n" else "Profile likelihood grid\n")
  print(summary(x), row.names = FALSE, ...)
  invisible(x)
}
