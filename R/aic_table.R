#' Rank fitted models by AIC, AICc, or BIC
#'
#' Creates a model-selection table from fitted \code{terradish} models using
#' AIC, AICc, or BIC.
#'
#' @param mod_list List of fitted \code{terradish} models.
#' @param AICc Should second-order AIC (Akaike's information criterion with
#'   small-sample correction) be used instead of AIC?  When \code{TRUE}, the
#'   correction uses \eqn{n} = number of focal sampling sites (not the number
#'   of pairwise observations).  A common guideline is to prefer AICc over AIC
#'   when \eqn{n / K < 40}, where \eqn{K} is the number of estimated parameters.
#' @param BIC Should BIC be used instead of AIC? When \code{TRUE}, the
#'   penalty uses \eqn{n} = number of focal sampling sites (individuals or
#'   populations), the same sample size as AICc, not the number of pairwise
#'   observations. Pairs that share a site are not independent, so the number
#'   of pairs overstates the information in the data.
#' @param mod_names Optional model names. By default the right-hand side of
#'   each fitted formula is used. For MLPE measurement models with additional
#'   pairwise covariates, the default appends \code{[mlpe:n]}, where \code{n}
#'   is the number of added pairwise covariate columns.
#' @param verbose Should the table be printed to the console?
#'
#' @details
#' At nominal Wishart information, information criteria can favor extensions
#' that are unsupported across replicate histories. Use
#' \code{\link{terradish_cv_folds}} to select conductance terms and
#' \code{\link{terradish_rescale_nu}} to assess inferential sensitivity.
#'
#' Information-criterion comparison requires the same observed response,
#' focal sites, graph domain, and likelihood family. Wishart fits
#' must also use the same effective degrees of freedom, \code{nu}.
#' \code{leastsquares} and \code{mlpe} are Gaussian likelihoods for the same
#' pairwise-distance response and can be ranked when those conditions hold.
#' \code{generalized_wishart} and \code{wishart_covariance} use different
#' response representations and must not be ranked together. Cross-family
#' rankings, such as \code{mlpe} versus \code{generalized_wishart}, are invalid.
#'
#' The function checks response values, model family, fitted dimensions,
#' recorded \code{nu}, and retained graph signatures. Older fits without
#' signatures require the user to verify the graph domain.
#'
#' Models need a verifiable common graph domain, ordered focal sites,
#' response, likelihood family, and effective Wishart information. New fits
#' retain a fingerprint for comparison after slimming. Candidates that
#' fail either optimization are shown with missing deltas and weights.
#'
#' @return A data frame with one row per model, sorted from best to worst:
#'   \code{model} (the label), \code{K} (number of estimated parameters,
#'   conductance plus nuisance), the criterion (\code{AIC}, \code{AICc}, or
#'   \code{BIC}; smaller is better), its difference from the best model
#'   (\code{Delta_AIC} and so on), the model weight and cumulative weight,
#'   and \code{loglik}. The \code{converged} column is true only when both the
#'   outer optimizer and final nuisance optimization record code 0. Missing
#'   convergence diagnostics in older objects are treated as unverified (false);
#'   \code{boundary} marks active parameter bounds or no resistance structure.
#'   A warning identifies tables containing nonconverged or boundary fits.
#'
#' @section Worked example:
#' See \code{vignette("v04-model-comparison", package = "terradish")} for
#' compatible model rankings, coefficient plots, and predictive comparisons.
#'
#' @seealso \code{\link{terradish_cv_folds}} for predictive comparison,
#'   \code{\link{terradish_rescale_nu}} for sensitivity to \code{nu}, and
#'   \code{\link[=terradish_methods]{anova()}} for nested likelihood-ratio
#'   tests.
#'
#' @family inference and model comparison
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
#' coords <- coords[keep]
#' Fst <- melip.Fst[keep, keep]
#' surface <- conductance_surface(covariates, coords)
#'
#' fit1 <- terradish(Fst ~ altitude + forestcover, surface,
#'                   measurement_model = mlpe)
#' fit2 <- terradish(Fst ~ altitude * forestcover, surface,
#'                   measurement_model = mlpe)
#'
#' # One row per model, best first. K counts conductance plus nuisance
#' # parameters; Delta_AIC is the difference from the best model.
#' aic_table(list(fit1, fit2))
#' aic_table(list(fit1, fit2), AICc = TRUE)
#' }
#' @export
aic_table <- function(mod_list, AICc = FALSE, BIC = FALSE, mod_names = NULL, verbose = FALSE)
{
  .terradish_assert_comparable_fits(mod_list, purpose = "information criterion")

  if (is.null(mod_names))
    mod_names <- vapply(mod_list, .default_model_name, character(1))

  mod_loglik <- vapply(mod_list, function(x) x$loglik, numeric(1))
  mod_AIC <- vapply(mod_list, function(x) x$aic, numeric(1))
  mod_df <- vapply(mod_list, function(x) x$df, numeric(1))

  converged <- vapply(mod_list, .terradish_fit_converged, logical(1))
  deltas <- function(value) {
    eligible <- converged & is.finite(value)
    delta <- weight <- rep(NA_real_, length(value))
    if (any(eligible))
    {
      delta[eligible] <- value[eligible] - min(value[eligible])
      wt <- exp(-0.5 * delta[eligible])
      weight[eligible] <- wt / sum(wt)
    }
    list(delta = delta, weight = weight)
  }

  if (!isTRUE(AICc) && !isTRUE(BIC))
  {
    rank <- deltas(mod_AIC)
    delta <- rank$delta
    wt <- rank$weight
    tab <- data.frame(model = mod_names,
                      K = mod_df,
                      AIC = mod_AIC,
                      Delta_AIC = delta,
                      AIC_wt = wt,
                      .fit_index = seq_along(mod_list),
                      row.names = NULL)
    tab <- tab[order(is.na(tab$Delta_AIC), tab$AIC), , drop = FALSE]
    tab$Cum.wt <- cumsum(tab$AIC_wt)
    tab$loglik <- mod_loglik[tab$.fit_index]

    tab[, 3:7] <- round(tab[, 3:7], digits = 4)
  }
  else if (isTRUE(AICc))
  {
    if (isTRUE(BIC))
      stop("Set only one of `AICc` or `BIC` to TRUE")

    mod_n <- vapply(mod_list, function(x) x$dim[["focal"]], numeric(1))
    if (any(mod_n <= mod_df + 1))
      stop("AICc is undefined when the number of focal sites is not greater than K + 1.",
           call. = FALSE)
    mod_AICc <- -2 * mod_loglik + 2 * mod_df * (mod_n / (mod_n - mod_df - 1))
    rank <- deltas(mod_AICc)
    delta <- rank$delta
    wt <- rank$weight
    tab <- data.frame(model = mod_names,
                      K = mod_df,
                      AIC = mod_AIC,
                      AICc = mod_AICc,
                      Delta_AICc = delta,
                      AICc_wt = wt,
                      .fit_index = seq_along(mod_list),
                      row.names = NULL)
    tab <- tab[order(is.na(tab$Delta_AICc), tab$AICc), , drop = FALSE]
    tab$Cum.wt <- cumsum(tab$AICc_wt)
    tab$loglik <- mod_loglik[tab$.fit_index]

    tab[, 3:8] <- round(tab[, 3:8], digits = 4)
  }
  else
  {
    # sample size is the number of focal sites, as for AICc; the pairwise
    # observations are not independent and are not counted
    mod_n <- vapply(mod_list, function(x) x$dim[["focal"]], numeric(1))
    mod_BIC <- -2 * mod_loglik + mod_df * log(mod_n)
    rank <- deltas(mod_BIC)
    delta <- rank$delta
    wt <- rank$weight
    tab <- data.frame(model = mod_names,
                      K = mod_df,
                      AIC = mod_AIC,
                      BIC = mod_BIC,
                      Delta_BIC = delta,
                      BIC_wt = wt,
                      .fit_index = seq_along(mod_list),
                      row.names = NULL)
    tab <- tab[order(is.na(tab$Delta_BIC), tab$BIC), , drop = FALSE]
    tab$Cum.wt <- cumsum(tab$BIC_wt)
    tab$loglik <- mod_loglik[tab$.fit_index]

    tab[, 3:8] <- round(tab[, 3:8], digits = 4)
  }

  tab$converged <- converged[tab$.fit_index]
  tab$boundary <- vapply(mod_list, function(fit)
    isTRUE(fit$convergence$boundary) || isTRUE(fit$fit$boundary), logical(1))[tab$.fit_index]
  tab$.fit_index <- NULL
  if (any(!tab$converged | tab$boundary))
    warning("Some models have not converged or have parameters on a boundary; inspect fit diagnostics before ranking.",
            call. = FALSE)
  if (isTRUE(verbose))
    print(tab, row.names = FALSE)
  else
    tab
}

.model_rhs_label <- function(model_formula)
{
  if (!inherits(model_formula, "formula"))
    return(NULL)

  if (length(model_formula) >= 3L)
    return(paste(deparse(model_formula[[3]]), collapse = ""))
  if (length(model_formula) == 2L)
    return(paste(deparse(model_formula[[2]]), collapse = ""))

  NULL
}

.model_formula_label <- function(mod)
{
  rhs <- .model_rhs_label(mod$formula)
  if (!is.null(rhs))
    return(rhs)

  call_formula <- mod$call$formula
  rhs <- .model_rhs_label(call_formula)
  if (!is.null(rhs))
    return(rhs)

  if (is.call(call_formula) && length(call_formula) >= 3L)
    return(paste(deparse(call_formula[[3]]), collapse = ""))
  if (is.call(call_formula) && length(call_formula) == 2L)
    return(paste(deparse(call_formula[[2]]), collapse = ""))

  "<unknown>"
}

.mlpe_covariate_count <- function(mod)
{
  measurement_model <- mod$submodels$g
  if (!is.function(measurement_model))
    return(0L)

  pairwise_covariates <- attr(measurement_model, "pairwise_covariates",
                              exact = TRUE)
  if (is.null(pairwise_covariates))
    return(0L)

  pairwise_mat <- tryCatch(as.matrix(pairwise_covariates),
                           error = function(e) NULL)
  if (is.null(pairwise_mat))
    return(0L)

  n_covariates <- ncol(pairwise_mat)
  if (!is.numeric(n_covariates) || length(n_covariates) != 1L ||
      is.na(n_covariates) || n_covariates < 1)
    return(0L)

  as.integer(n_covariates)
}

.default_model_name <- function(mod)
{
  base <- .model_formula_label(mod)
  n_mlpe <- .mlpe_covariate_count(mod)
  if (n_mlpe > 0L)
    paste0(base, " [mlpe:", n_mlpe, "]")
  else
    base
}

.terradish_measurement_model_name <- function(model)
{
  known <- c("leastsquares", "mlpe", "generalized_wishart", "wishart_covariance")
  ns_env <- asNamespace("terradish")
  for (nm in known)
  {
    obj <- get0(nm, envir = ns_env, mode = "function", inherits = FALSE)
    if (!is.null(obj) &&
        identical(formals(model), formals(obj)) &&
        identical(body(model), body(obj)))
      return(nm)
  }

  base_model <- attr(model, "base_model", exact = TRUE)
  if (is.character(base_model) && length(base_model) == 1L)
    return(base_model)

  NULL
}

.terradish_measurement_family <- function(model_name)
{
  if (!is.character(model_name) || length(model_name) != 1L)
    return(NULL)

  switch(model_name,
         leastsquares = "gaussian_distance",
         mlpe = "gaussian_distance",
         generalized_wishart = "generalized_wishart_distance",
         wishart_covariance = "wishart_covariance",
         NULL)
}

.terradish_comparison_contract <- function(measurement_model, nu = NULL,
                                           response = NULL)
{
  model_name <- .terradish_measurement_model_name(measurement_model)
  family <- .terradish_measurement_family(model_name)

  list(
    measurement_model = model_name,
    likelihood_family = family,
    nu = if (isTRUE(grepl("wishart", family, fixed = TRUE))) nu else NULL,
    response = response
  )
}

.terradish_fit_comparison_contract <- function(fit)
{
  contract <- fit$comparison
  if (!is.list(contract))
    contract <- list()

  measurement_model <- fit$submodels$g
  if (is.null(contract$measurement_model) && is.function(measurement_model))
    contract$measurement_model <- .terradish_measurement_model_name(measurement_model)
  if (is.null(contract$likelihood_family))
    contract$likelihood_family <- .terradish_measurement_family(contract$measurement_model)
  if (is.null(contract$response) && !is.null(fit$fit$response))
    contract$response <- fit$fit$response

  contract
}

.terradish_assert_comparable_fits <- function(fits, purpose = c("information criterion",
                                                                 "likelihood-ratio test",
                                                                 "cross-validation comparison"))
{
  purpose <- match.arg(purpose)
  if (length(fits) < 2L)
    stop("At least two fitted models are required for comparison.", call. = FALSE)

  dim_keys <- vapply(fits, function(x) paste(x$dim, collapse = "|"), character(1))
  if (length(unique(dim_keys)) != 1L)
    stop("Models must use the same focal sites and graph dimensions for a valid ",
         purpose, ".", call. = FALSE)

  contracts <- lapply(fits, .terradish_fit_comparison_contract)
  families <- vapply(contracts,
                     function(x) if (is.null(x$likelihood_family)) NA_character_ else x$likelihood_family,
                     character(1))
  known_families <- unique(stats::na.omit(families))
  if (anyNA(families))
    stop("Could not identify every model's likelihood family, so a valid ",
         purpose, " cannot be verified. Use a built-in measurement model or set ",
         "its `base_model` attribute to the corresponding built-in model.",
         call. = FALSE)
  if (length(known_families) > 1L)
    stop("Models use different likelihood families. Do not compare Gaussian distance, ",
         "generalized-Wishart distance, and covariance-Wishart fits by ", purpose, ".",
         call. = FALSE)

  response_id <- vapply(contracts, function(x) {
    if (!is.null(x$observations_id)) return(x$observations_id)
    if (!is.null(x$response)) return(.response_fingerprint(x$response))
    NA_character_
  }, character(1))
  if (anyNA(response_id) || length(unique(response_id)) != 1L)
    stop("Models must use the same response matrix, with verifiable identity, for a valid ",
         purpose, ".", call. = FALSE)

  site_ids <- Filter(Negate(is.null), lapply(fits, function(fit) fit$fit$site_ids))
  if (length(site_ids) > 1L &&
      !all(vapply(site_ids, identical, logical(1), site_ids[[1L]])))
    stop("Models must use the same focal site labels in the same order.", call. = FALSE)
  if (purpose == "information criterion")
  {
    domains <- vapply(contracts, function(x) if (is.null(x$graph_domain))
      NA_character_ else x$graph_domain, character(1))
    same <- !anyNA(domains) && length(unique(domains)) == 1L
    if (anyNA(domains))
    {
      # Older fits saved the full graph fingerprint instead of the domain.
      graphs <- lapply(contracts, function(x) x$graph)
      same <- !any(vapply(graphs, is.null, logical(1))) &&
        all(vapply(graphs, identical, logical(1), graphs[[1L]]))
    }
    if (!same)
      stop("Information criteria require verifiable common graph domain and focal sites. ",
           "Refit older objects with the current package.", call. = FALSE)
  }

  is_wishart <- grepl("wishart", families, fixed = TRUE)
  if (any(is_wishart, na.rm = TRUE))
  {
    nu <- vapply(contracts, function(x) {
      if (is.null(x$nu) || length(x$nu) != 1L) NA_real_ else as.numeric(x$nu)
    }, numeric(1))
    if (any(!is.finite(nu) | nu <= 0) || length(unique(nu)) != 1L)
      stop("Wishart models must use the same effective degrees of freedom (`nu`) for a valid ",
           purpose, ".", call. = FALSE)
  }

  invisible(contracts)
}
