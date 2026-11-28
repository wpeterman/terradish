#' Standard errors and confidence intervals for conductance parameters
#'
#' \code{vcov()} and \code{confint()} report the uncertainty of the fitted
#' conductance parameters from the curvature (observed information) of the
#' log-likelihood at the estimate. They work on a full or slim fit.
#' @param object A fitted \code{terradish} object.
#' @param parm Names or indices of parameters to include.
#' @param level Confidence level between zero and one. This is the quantity
#'   that \code{summary()} calls \code{conf.level} and that
#'   \code{conductance()} and \code{plot()} call \code{quantile}.
#' @param ... Unused arguments for generic compatibility.
#' @details
#' \strong{Reading the output.} Both functions are on the scale of
#' \code{coef()}: log conductance per unit of each covariate (per standard
#' deviation for covariates scaled with \code{\link{scale_covariates}}), and
#' map units for Gaussian \code{sigma.<layer>} smoothing scales.
#' \code{confint()} returns Wald intervals, the estimate plus or minus a
#' normal quantile times its standard error.
#' \code{sqrt(diag(vcov(fit)))} gives the standard errors that
#' \code{summary()} prints. Exponentiate a log-conductance estimate or
#' interval endpoint to read it as a conductance multiplier:
#' \code{exp(confint(fit))} is the interval for the ratio of conductance per
#' unit increase in the covariate, and an interval that excludes 1 on that
#' scale excludes zero on the log scale. Do not exponentiate rows for
#' Gaussian smoothing scales.
#'
#' The intervals are conditional on the fitted model. For Wishart fits they
#' also depend on the supplied \code{nu}: standard errors scale as
#' \code{1 / sqrt(nu)} (see \code{\link{terradish_rescale_nu}}). Uncertainty
#' in the nuisance parameters is reported separately by \code{summary()}.
#'
#' Gaussian scale intervals are Wald intervals truncated at the fitted bounds.
#' Stored profile intervals take precedence when their confidence level matches.
#' The observation count is the number of focal sites (individuals or
#' populations), the sample size that AICc and BIC use in
#' \code{\link{aic_table}}. Pairwise observations are not counted, because
#' pairs that share a site are not independent.
#'
#' When the observed information is singular, ill-conditioned, or indefinite,
#' covariance and interval matrices keep their dimensions with missing
#' entries, and their \code{status} attribute gives the reason. Conditioning
#' is judged after scaling the information to a unit diagonal, so changing a
#' covariate's units rescales its standard errors without making them
#' unavailable. A fit that stopped before convergence reports its local
#' curvature as a diagnostic, with a status that says so. \code{summary()}
#' reports outer and final measurement convergence together.
#' @return \code{vcov()} returns the named covariance matrix of the
#' conductance parameters, the inverse of the observed information, on the
#' scale of \code{coef()}. \code{confint()} returns a matrix with one row per
#' parameter and two columns holding the lower and upper Wald limits, labeled
#' by their percentiles. \code{nobs()} returns the number of focal sites.
#' @name terradish_inference
#' @family inference and model comparison
#' @seealso \code{\link{terradish}}, \code{\link{slim_terradish}},
#'   \code{\link{gaussian_scale_profile}}, \code{\link{terradish_rescale_nu}}
#' @template small-wishart-fit
#' @examples
#' coef(fit)       # Relative log conductance per unit of x.
#' vcov(fit)       # Joint uncertainty in conductance parameters.
#' confint(fit)    # A model-based interval conditional on the supplied nu.
#' exp(confint(fit))  # The same interval as a conductance multiplier.
#' nobs(fit)       # Number of focal sites, the sample size for AICc and BIC.
#' @importFrom stats BIC nobs vcov confint
NULL

.no_structure_boundary <- function(fit) {
  if (is.null(fit$no_structure_boundary)) isTRUE(fit$boundary)
  else isTRUE(fit$no_structure_boundary)
}

# All reported Wald uncertainty uses observed information on the same
# parameter scale. Keep estimates and explain unavailable uncertainty.
.information_covariance <- function(H, parameters, omit = character())
{
  n <- length(parameters)
  V <- matrix(NA_real_, n, n, dimnames = list(parameters, parameters))
  if (!n) return(V)
  free <- setdiff(seq_len(n), match(omit, parameters, nomatch = 0L))
  if (!length(free)) return(V)
  if (!is.matrix(H) || !identical(dim(H), c(n, n)))
    return(.with_result_status(V, "missing_information", "The fit lacks the recorded information matrix."))
  H <- H[free, free, drop = FALSE]
  if (any(!is.finite(H)))
    return(.with_result_status(V, "nonfinite_information", "The observed information has nonfinite entries."))
  H <- (H + t(H)) / 2
  unusable <- function() .with_result_status(V, "unusable_information",
    "Wald uncertainty is unavailable because the observed information is singular, ill-conditioned, or indefinite.")
  # Judge conditioning on the unit-diagonal (correlation) scale so that a
  # change of parameter units cannot make regular information look singular.
  scale <- diag(H)
  if (any(scale <= 0)) return(unusable())
  scale <- sqrt(scale)
  R <- H / outer(scale, scale)
  values <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  if (min(values) <= sqrt(.Machine$double.eps) * max(abs(values))) return(unusable())
  V[free, free] <- chol2inv(chol(R)) / outer(scale, scale)
  V
}

.terradish_conductance_vcov <- function(fit)
{
  theta <- coef(fit)
  n <- length(theta)
  if (!n)
    return(.with_result_status(matrix(numeric(), 0L, 0L), "no_coefficients",
      if (identical(fit$convergence$criterion, "no_conductance_parameters"))
        "The uniform model has no estimated conductance coefficients."
      else "Conductance coefficients are unidentified or unavailable."))
  H <- if (!is.null(fit$mle$hessian)) -fit$mle$hessian else fit$fit$hessian
  parameters <- names(theta)
  if (is.null(parameters)) parameters <- as.character(seq_len(n))
  V <- .information_covariance(H, parameters)
  if (is.null(attr(V, "status", exact = TRUE)) &&
      (isFALSE(fit$convergence$code == 0L) ||
       isFALSE(fit$fit$subproblem$convergence == 0L)))
    V <- .with_result_status(V, "nonconverged_fit",
      "These local curvature values are diagnostic because fit convergence was not established.")
  V
}

.confidence_level <- function(level, label)
{
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1)
    stop(label, " must be one number strictly between zero and one.", call. = FALSE)
  invisible(level)
}

.nuisance_omitted <- function(fit)
{
  c(if (isTRUE(fit$fit$rho_boundary)) "rho",
    if (isTRUE(fit$fit$residual_variance_zero_limit)) "sigma")
}

.wishart_kernel_parameters <- function(fit)
{
  family <- .terradish_fit_comparison_contract(fit)$likelihood_family
  if (is.null(family) || !family %in% c("wishart_covariance", "generalized_wishart_distance"))
    return(character())
  grep("^lambda_", rownames(fit$fit$phi), value = TRUE)
}

.graph_fingerprint <- function(graph) {
  path <- tempfile("terradish-graph-")
  on.exit(unlink(path))
  saveRDS(list(adj = graph$adj, demes = graph$demes,
               coordinates = graph$vertex_coordinates, x = graph$x), path,
          compress = FALSE, version = 2)
  unname(tools::md5sum(path))
}

# Fits pass the site labels they actually used, which may come from the
# response when the graph has none, so graphs that differ only in whether
# they carry those labels describe the same domain.
.graph_domain_fingerprint <- function(graph, sites = graph$site_ids)
{
  .cv_signature(list(adj = graph$adj, demes = graph$demes, sites = sites,
                     coordinates = graph$vertex_coordinates, crs = graph$crs))
}

.response_fingerprint <- function(S)
{
  .cv_signature(list(dim = dim(S), values = as.numeric(S)))
}

.measurement_columns <- function(model) {
  pairwise <- attr(model, "pairwise_covariates", exact = TRUE)
  if (!is.null(pairwise)) return(as.matrix(pairwise))
  kernels <- attr(model, "kernel_covariates", exact = TRUE)
  if (is.null(kernels)) return(NULL)
  distances <- attr(kernels, "distances", exact = TRUE)
  out <- vapply(seq_len(dim(distances)[3]), function(k)
    distances[, , k][lower.tri(distances[, , k])], numeric(choose(dim(distances)[1], 2)))
  colnames(out) <- dimnames(distances)[[3]]
  out
}

.chibar_probability <- function(statistic, k) {
  if (statistic <= 0) return(1)
  sum(stats::dbinom(seq_len(k), k, .5) *
        stats::pchisq(statistic, seq_len(k), lower.tail = FALSE))
}

#' @rdname terradish_inference
#' @export
vcov.terradish <- function(object, ...) {
  .terradish_conductance_vcov(object)
}

#' @rdname terradish_inference
#' @export
nobs.terradish <- function(object, ...) {
  # focal sites (individuals or populations), not site pairs
  n <- object$dim[["focal"]]
  if (is.null(n))
    .terradish_unavailable("nobs()", "missing_site_count", "The fit lacks its focal site count.")
  n
}

#' @rdname terradish_inference
#' @method nobs radish
#' @export
nobs.radish <- nobs.terradish

#' @rdname terradish_inference
#' @method vcov radish
#' @export
vcov.radish <- vcov.terradish

#' @rdname terradish_inference
#' @export
confint.terradish <- function(object, parm, level = 0.95, ...) {
  .confidence_level(level, "level")
  theta <- coef(object)
  V <- .terradish_conductance_vcov(object)
  if (missing(parm)) parm <- rownames(V)
  if (is.numeric(parm)) parm <- rownames(V)[parm]
  if (anyNA(parm) || !all(parm %in% rownames(V)))
    stop("Unknown parameter in parm.", call. = FALSE)
  se <- sqrt(diag(V))
  z <- stats::qnorm((1 + level) / 2)
  out <- cbind(theta - z * se, theta + z * se)
  rownames(out) <- rownames(V)
  colnames(out) <- paste0(format(100 * c((1 - level) / 2, (1 + level) / 2), trim = TRUE), " %")
  info <- object$gaussian_scale_info
  if (is.null(info) && !is.null(object$submodels$f_internal))
    info <- attr(object$submodels$f_internal, "gaussian_scale_info")
  if (!is.null(info) && length(theta)) {
    sigma_names <- paste0("sigma.", info$scale_vars)
    out[sigma_names, 1] <- pmax(out[sigma_names, 1], info$lower[info$scale_vars])
    out[sigma_names, 2] <- pmin(out[sigma_names, 2], info$upper[info$scale_vars])
    attr(out, "note") <- "Gaussian scale Wald intervals are truncated at the fitted bounds."
    for (layer in names(object$scale_profiles)) {
      profile <- object$scale_profiles[[layer]]
      if (isTRUE(all.equal(profile$level, level))) {
        out[paste0("sigma.", layer), ] <- profile$interval
        attr(out, "note") <- "Stored Gaussian profile intervals are used where available; remaining scale intervals are truncated Wald intervals."
      }
    }
  }
  note <- attr(out, "note")
  out <- out[parm, , drop = FALSE]
  if (!is.null(note)) attr(out, "note") <- note
  attr(out, "status") <- attr(V, "status", exact = TRUE)
  out
}

#' @rdname terradish_inference
#' @method confint radish
#' @export
confint.radish <- confint.terradish

#' Rescale the effective information in a Wishart fit
#'
#' Changes \code{nu} without refitting the coefficients. Wishart objectives
#' and their derivatives are proportional to this user-supplied quantity.
#' @param fit A full or slim fitted Wishart model.
#' @param nu New finite, positive value of \code{nu}.
#' @return A fitted object with rescaled likelihood, curvature, AIC, and
#' comparison metadata. Estimates are unchanged; \code{nu_original} records
#' the original value across repeated rescalings. Standard errors computed by
#' \code{summary()} and \code{vcov()} use the rescaled curvature.
#' @details This is a sensitivity calculation, not an estimate of effective
#' information. It does not remedy misspecification or dependent histories.
#' If \code{nu} is divided by 20, standard errors grow by \code{sqrt(20)};
#' the likelihood and likelihood-ratio statistics are divided by 20. AIC
#' changes because its likelihood term changes while its parameter penalty
#' stays fixed. Report conclusions over a scientifically plausible range.
#' @seealso \code{\link{terradish_inference}}, \code{\link{aic_table}},
#'   \code{\link{terradish_cv_folds}}
#' @family inference and model comparison
#' @template small-wishart-fit
#' @examples
#' sensitivity <- terradish_rescale_nu(fit, nu = 50)
#' rbind(original = coef(fit), sensitivity = coef(sensitivity))
#' rbind(original = sqrt(diag(vcov(fit))),
#'       sensitivity = sqrt(diag(vcov(sensitivity))))
#' @export
terradish_rescale_nu <- function(fit, nu) {
  family <- .terradish_fit_comparison_contract(fit)$likelihood_family
  if (length(family) != 1L || !family %in% c("wishart_covariance", "generalized_wishart_distance"))
    stop("`fit` must use a Wishart likelihood.", call. = FALSE)
  old <- fit$comparison$nu
  if (length(nu) != 1L || !is.finite(nu) || nu <= 0 ||
      length(old) != 1L || !is.finite(old) || old <= 0)
    stop("Both original and new `nu` must be finite and positive.", call. = FALSE)
  ratio <- nu / old
  scaled_names <- c("objective", "loglik", "gradient", "gradient_internal",
    "hessian", "hessian_internal", "phi_hessian", "partial_X", "partial_S",
    "num_gradient", "num_hessian", "num_partial_X", "num_partial_S")
  for (part in c("mle", "fit"))
    for (name in intersect(names(fit[[part]]), scaled_names))
      if (is.numeric(fit[[part]][[name]])) fit[[part]][[name]] <- fit[[part]][[name]] * ratio
  if (!is.null(fit$fit$phi_vcov_joint)) fit$fit$phi_vcov_joint <- fit$fit$phi_vcov_joint / ratio
  fit$loglik <- fit$loglik * ratio
  fit$aic <- -2 * fit$loglik + 2 * fit$df
  fit$comparison$nu <- nu
  fit$call$nu <- nu
  if (is.null(fit$nu_original)) fit$nu_original <- old
  if (!is.null(fit$convergence$max_abs_projected_gradient))
    fit$convergence$max_abs_projected_gradient <- fit$convergence$max_abs_projected_gradient * ratio
  # A profile interval belongs to the original objective scale; its grid can
  # be reused later, but retaining the old interval would be misleading.
  fit$scale_profiles <- NULL
  fit
}

#' Express environmental effects in resistance-distance units
#'
#' Reports the resistance-distance equivalent of one unit of environmental
#' difference, using the environmental coefficient divided by the resistance
#' coefficient in the additive measurement model.
#' @param fit A fitted model from \code{mlpe_covariates()} or
#'   \code{wishart_covariates()}, or a fit with no environmental terms.
#' @return A data frame with covariate, ratio, SE, lower, upper, and family.
#'   Intervals use a 95 percent delta-method approximation based on the joint
#'   covariance of both coefficients, including fitted-conductance uncertainty.
#'   When that information is singular or ill-conditioned, the ratios are kept
#'   with missing \code{SE} and limits, and the \code{"status"} attribute gives
#'   the reason. A fit that did not converge carries a diagnostic status.
#'   Fits without environmental terms return a zero-row data frame.
#' @details The ratios are \eqn{\gamma_k/\beta} for MLPE and
#'   \eqn{\lambda_k/\tau} for Wishart models. They require the same environmental
#'   transform and scaling for comparison. Their interpretation agrees exactly
#'   for the same covariance-derived distance and approximately for distances
#'   that scale linearly with it. Separate fits estimate their own conductance
#'   surfaces, so their resistance distances can differ. Absolute measurement
#'   coefficients are not comparable across families.
#'
#'   A zero resistance coefficient gives undefined ratios and uncertainty,
#'   returned as NA. A zero Wishart kernel coefficient receives a one-sided
#'   upper limit and no symmetric lower limit. Boundary inference remains
#'   approximate. The distance-equivalent ratio interpretation also appears in
#'   BEDASSLE, although that model uses geographic rather than resistance distance.
#' @references Bradburd GS, Ralph PL, Coop GM (2013). Disentangling the effects
#'   of geographic and ecological isolation on genetic differentiation.
#'   Evolution, 67, 3258--3273. \doi{10.1111/evo.12193}.
#' @seealso \code{\link{pairwise_covariates}}, \code{\link{mlpe_covariates}},
#'   \code{\link{wishart_covariates}}, \code{\link{terradish_rescale_nu}}
#' @family inference and model comparison
#' @template small-wishart-fit
#' @examples
#' environment <- pairwise_covariates(
#'   pairwise_endpoint_covariates(data.frame(climate = c(2, 4, 1, 7, 5, 9))))
#' measurement <- wishart_covariates(environment, model = "wishart_covariance")
#' kernel <- attr(measurement, "kernel_covariates")[, , 1]
#' response <- response + 0.1 * kernel
#' joint <- terradish(response ~ x, graph, measurement_model = measurement,
#'                    nu = 1000)
#' terradish_ibe_ratio(joint)
#' # Each ratio is the resistance-distance equivalent of one unit of difference.
#' @export
terradish_ibe_ratio <- function(fit) {
  phi <- fit$fit$phi[, 1]
  family <- .terradish_fit_comparison_contract(fit)$likelihood_family
  lambda <- .wishart_kernel_parameters(fit)
  gamma <- if (identical(family, "gaussian_distance"))
    intersect(colnames(fit$comparison$measurement_columns), names(phi)) else character()
  environmental <- c(lambda, gamma)
  out <- data.frame(covariate = environmental, ratio = rep(NA_real_, length(environmental)),
    SE = rep(NA_real_, length(environmental)), lower = rep(NA_real_, length(environmental)),
    upper = rep(NA_real_, length(environmental)),
    family = rep(if (is.null(family)) NA_character_ else family, length(environmental)))
  if (!length(environmental)) return(out)
  denominator <- if (length(lambda)) "tau" else "beta"
  if (!is.finite(phi[denominator]) || phi[denominator] == 0) {
    attr(out, "note") <- "The resistance coefficient is zero; environmental ratios are undefined."
    return(out)
  }
  out$ratio <- unname(phi[environmental] / phi[denominator])
  V <- fit$fit$phi_vcov_joint
  if (is.null(V))
    return(.with_result_status(out, "missing_information",
      "This fit lacks joint nuisance covariance. Refit with the current package."))
  # The joint covariance follows the shared information policy; keep the
  # point ratios and report its reason when uncertainty is unavailable.
  status <- attr(V, "status", exact = TRUE)
  if (!is.null(status))
    return(.with_result_status(out, status$code, status$reason))
  for (i in seq_along(environmental)) {
    nm <- environmental[i]
    derivative <- c(1 / phi[denominator], -phi[nm] / phi[denominator]^2)
    block <- V[c(nm, denominator), c(nm, denominator), drop = FALSE]
    variance <- as.numeric(crossprod(derivative, block %*% derivative))
    if (is.finite(variance) && variance >= 0) out$SE[i] <- sqrt(variance)
    out$lower[i] <- out$ratio[i] - qnorm(.975) * out$SE[i]
    out$upper[i] <- out$ratio[i] + qnorm(.975) * out$SE[i]
    if (nm %in% lambda && phi[nm] == 0) {
      out$lower[i] <- NA_real_
      out$upper[i] <- qnorm(.95) * out$SE[i]
    }
  }
  if (anyNA(out$SE))
    out <- .with_result_status(out, "unusable_information",
      "Joint information does not give finite uncertainty for every environmental ratio.")
  else if (isFALSE(fit$convergence$code == 0L) ||
           isFALSE(fit$fit$subproblem$convergence == 0L))
    out <- .with_result_status(out, "nonconverged_fit",
      "These local curvature values are diagnostic because fit convergence was not established.")
  out
}
