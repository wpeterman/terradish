#' Change in genetic distance across an MLPE pairwise covariate contrast
#'
#' Computes the expected change in the genetic-distance response associated
#' with changing one or more pairwise covariates in an
#' \code{\link{mlpe_covariates}} measurement model.  This is useful for
#' interpreting IBE coefficients, which are profiled nuisance parameters rather
#' than conductance-surface coefficients.
#'
#' @param object A fitted \code{terradish} model whose measurement model was
#'   created with \code{\link{mlpe_covariates}}.
#' @param covariate Optional character vector naming the pairwise covariates to
#'   summarize.  Defaults to all pairwise covariates stored in the measurement
#'   model.
#' @param probs Numeric vector of length two giving the lower and upper
#'   quantiles used to define the contrast when \code{values} is \code{NULL}.
#'   Defaults to the 10th and 90th percentiles.
#' @param values Optional numeric vector of length two giving explicit lower
#'   and upper covariate values for a single \code{covariate}.  Alternatively,
#'   provide a named list with one length-two numeric vector per covariate.
#' @param conf.level Confidence level for the Wald confidence interval.
#'
#' @details
#' For a model fitted with \code{mlpe_covariates()}, the pairwise mean structure
#' includes terms of the form \eqn{\gamma Z_{ij}}.  This function reports
#' \eqn{\gamma (z_{\mathrm{high}} - z_{\mathrm{low}})}, the expected response-scale change in
#' genetic distance across the requested covariate contrast, conditional on the
#' fitted conductance surface.
#'
#' The interval uses the conditional standard error for the MLPE covariate
#' coefficient from \code{summary(object)} and treats the selected covariate
#' contrast as fixed.
#' The reported contrast is a conditional association under the fitted MLPE
#' model. It is not a causal effect or proof that IBE has been separated from
#' IBR or other spatially correlated predictors.
#'
#' @return A data frame with one row per covariate and columns describing the
#'   low and high covariate values, the contrast, estimated response-scale
#'   change, confidence limits, and confidence level.
#'
#' @section Worked examples:
#' \code{vignette("v08-ibe-ibr-workflow", package = "terradish")}.
#'
#' @seealso \code{\link{mlpe_covariates}},
#'   \code{\link{pairwise_endpoint_covariates}}, \code{\link{terradish}}
#'
#' @family inference and model comparison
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
#'
#' # site-level altitude, turned into a pairwise |difference| IBE predictor
#' site_altitude <- data.frame(
#'   altitude = terra::extract(terra::unwrap(melip.altitude), coords)[, 2])
#' g_joint <- mlpe_covariates(site_altitude)
#'
#' # joint isolation by environment and isolation by resistance
#' fit_joint <- terradish(Fst ~ altitude + forestcover, data = surface,
#'                        conductance_model = loglinear_conductance,
#'                        measurement_model = g_joint)
#'
#' # Expected change in genetic distance across the covariate's 10th-to-90th
#' # percentile spread, on the response scale rather than the log scale.
#' change <- mlpe_response_change(fit_joint)
#' change
#'
#' # A narrower, interquartile contrast
#' mlpe_response_change(fit_joint, probs = c(0.25, 0.75))
#' }
#'
#' @export
mlpe_response_change <- function(object,
                                 covariate = NULL,
                                 probs = c(0.1, 0.9),
                                 values = NULL,
                                 conf.level = 0.95)
{
  if (!inherits(object, c("terradish", "radish")))
    stop("`object` must be a fitted terradish model")

  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      is.na(conf.level) || conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be a single number between 0 and 1")

  zmat <- object$comparison$measurement_columns
  if (is.null(zmat))
  {
    pairs <- attr(object$submodels$g, "pairwise_covariates", exact = TRUE)
    if (!is.null(pairs)) zmat <- .as_pairwise_covariate_matrix(pairs)
  }
  family <- .terradish_fit_comparison_contract(object)$likelihood_family
  if (is.null(zmat) || !identical(family, "gaussian_distance"))
    .terradish_unavailable("MLPE effect contrast", "missing_pairwise_covariates",
      "MLPE effect contrasts require retained pairwise covariates from mlpe_covariates().")
  phi <- .conditional_phi_table(object$fit$phi[, 1L], object$fit$phi_hessian,
                                 conf.level, omit = .nuisance_omitted(object))
  table <- phi$table
  available <- intersect(colnames(zmat), rownames(table))
  if (!length(available))
    stop("no pairwise covariate coefficients were found in `summary(object)$phi_table`")

  if (is.null(covariate))
    covariate <- available
  else
  {
    missing <- setdiff(covariate, available)
    if (length(missing))
      stop("unknown pairwise covariate(s): ", paste(missing, collapse = ", "))
  }

  if (!is.null(values) && length(covariate) > 1L && !is.list(values))
    stop("`values` must be a named list when summarizing multiple covariates")

  if (is.null(values))
  {
    if (!is.numeric(probs) || length(probs) != 2L || anyNA(probs) ||
        any(probs < 0 | probs > 1) || probs[1] >= probs[2])
      stop("`probs` must contain two increasing probabilities in [0, 1]")
  }

  zcrit <- qnorm((1 + conf.level) / 2)

  rows <- lapply(covariate, function(nm) {
    vals <- .mlpe_response_change_values(nm, zmat, values, probs)
    contrast <- vals[2] - vals[1]
    estimate <- table[nm, "Estimate"] * contrast
    se <- table[nm, "Std. Error"] * abs(contrast)

    data.frame(
      covariate = nm,
      low = vals[1],
      high = vals[2],
      contrast = contrast,
      estimate = estimate,
      conf.low = estimate - zcrit * se,
      conf.high = estimate + zcrit * se,
      conf.level = conf.level,
      row.names = NULL
    )
  })

  out <- do.call(rbind, rows)
  attr(out, "status") <- phi$status
  out
}

.mlpe_response_change_values <- function(covariate, zmat, values, probs)
{
  if (is.null(values))
    return(as.numeric(stats::quantile(zmat[, covariate], probs = probs,
                                      names = FALSE, na.rm = TRUE)))

  vals <- if (is.list(values))
  {
    if (is.null(names(values)) || !covariate %in% names(values))
      stop("`values` must contain an entry named ", covariate)
    values[[covariate]]
  }
  else
  {
    values
  }

  if (!is.numeric(vals) || length(vals) != 2L || anyNA(vals))
    stop("each `values` entry must be a length-two numeric vector")
  as.numeric(vals)
}
