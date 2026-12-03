#' Wishart covariance measurement model
#'
#' A function of class \code{"terradish_measurement_model"} that evaluates a
#' Wishart likelihood for an observed genetic \strong{covariance} matrix.
#' This is the natural model when raw genotype data are summarized with
#' \code{\link{cov_from_genetic_data}} or \code{\link{cov_from_biallelic}}
#' rather than as pairwise distances. For an admissible squared-distance
#' representation coherently related to a centered positive semidefinite
#' covariance matrix, use \code{\link{generalized_wishart}}. For other pairwise
#' distances, use \code{\link{mlpe}} or \code{\link{leastsquares}}.
#'
#' @param E Conductance-implied covariance matrix: the generalized inverse of
#'   the graph Laplacian at the current conductance parameters.  Passed
#'   automatically by the optimizer; users normally do not call this function
#'   directly.
#' @param S Square, symmetric matrix of observed population-level genetic
#'   covariance.  Typically the output of \code{\link{cov_from_genetic_data}}
#'   or \code{\link{cov_from_biallelic}}.  Must have the same dimensions as
#'   \code{E}. After centering on site contrasts (both site dimensions, the
#'   scale the likelihood uses), \code{S} must be positive semidefinite within
#'   numerical tolerance. Rank-deficient responses are accepted when the
#'   fitted covariance scale remains estimable.
#' @param phi Named numeric vector of nuisance parameters \code{(tau, sigma)}.
#'   Omit to obtain least-squares starting values.
#' @param nu One finite positive number describing effective Wishart information.
#'   You must supply it; the fit does not estimate it. The number of markers
#'   is a common working choice, but it is not a validated effective value.
#'   See the effective-information section and report sensitivity across
#'   plausible values with \code{\link{terradish_rescale_nu}}.
#' @param gradient Logical. Compute gradient of the negative log-likelihood
#'   with respect to \code{phi}?
#' @param hessian Logical. Compute Hessian with respect to \code{phi}?
#' @param partial Logical. Compute second partial derivatives with respect to
#'   \code{phi}, \code{E}, and \code{S}?
#' @param nonnegative Unused; present for interface consistency.
#' @param validate Logical. Numerically validate gradients and Hessians via
#'   \pkg{numDeriv}? Very slow; for debugging small examples only.
#'
#' @details
#' The nuisance parameters are:
#' \describe{
#'   \item{\code{tau}}{Nonnegative scale applied to the conductance-implied
#'     covariance \code{E}. A value near zero signals no detectable graph-kernel
#'     contribution under this response and model.}
#'   \item{\code{sigma}}{Log-scale nugget: the identity component added to the
#'     model covariance is \eqn{\exp(\sigma)}. It captures diagonal variation
#'     not represented by the graph covariance, including sampling variation
#'     and model mismatch. It is not a smoothing scale or a direct estimate of
#'     genetic drift or population size.}
#' }
#'
#' The fitted covariance is \eqn{\Sigma = \tau E + \exp(\sigma) I}.  The
#' likelihood is evaluated on orthonormal site contrasts. Let \eqn{L} have
#' \eqn{n-1} orthonormal columns perpendicular to the constant vector, and let
#' \eqn{\tilde\Sigma = L^T\Sigma L} and \eqn{\tilde S = L^T S L}. The
#' negative log-likelihood, omitting terms constant in the fitted parameters
#' for a fixed response and supplied \eqn{\nu}, is:
#'
#' \deqn{-\ell = \frac{\nu}{2} \left[ \log|\tilde\Sigma| + \mathrm{tr}(\tilde\Sigma^{-1} \tilde S) \right]}
#'
#' The response is a sample covariance on site contrasts with effective
#' degrees of freedom \eqn{\nu}. Adding a constant to every entry of \code{S}
#' or centering it across sites does not change this objective. This is the
#' same objective as \code{generalized_wishart(dist_from_cov(S))}; the nugget
#' contributes \eqn{2\exp(\sigma)} to the expected squared distances.
#' Working on contrasts discards only the overall site-mean direction, which
#' carries no information in a centered genetic covariance.
#'
#' \strong{Preparing the response.} Use a coherent covariance construction,
#' such as \code{diagonal = "gower"} for grouped data in landgraph. A
#' \code{"within"} diagonal is on a different scale and is unsuitable for
#' Wishart fitting, even when the matrix happens to be positive definite.
#' Per-locus standardization up-weights rare variants; filter by minor-allele
#' frequency and assess sensitivity. Unequal group sizes create unequal
#' sampling variance that a common diagonal nugget does not automatically fix.
#'
#' During fitting, \code{\link{terradish}} checks very small nugget estimates
#' for false convergence on the log scale. Improving finite-variance starts
#' retain the supplied bounds. An unrestricted nugget can instead be represented
#' at a verified numerical zero limit: its finite log value gives a positive
#' variance below floating-point covariance precision, and the one-sided
#' variance gradient must satisfy the stopping tolerance. This does not change
#' the likelihood or override fixed parameters. The fitted object records
#' \code{fit$residual_variance_zero_limit}; \code{summary()} omits Wald
#' uncertainty for \code{sigma} at that limit.
#'
#' @section Worked examples:
#' \code{vignette("v02-wishart-covariance", package = "terradish")},
#' \code{vignette("v09-individual-salamanders", package = "terradish")}.
#'
#' @references
#' Hanks EM, Hooten MB (2013). Circuit theory and model-based inference for
#' landscape connectivity. Journal of the American Statistical Association,
#' 108, 22--33. \doi{10.1080/01621459.2012.724647}.
#'
#' @seealso \code{\link{cov_from_genetic_data}}, \code{\link{cov_from_biallelic}},
#'   \code{\link{generalized_wishart}}, \code{\link{wishart_covariates}},
#'   \code{\link{simulate_covariance_response}}, \code{\link{terradish}}
#'
#' @family measurement models
#'
#' @return When \code{phi} is missing, a list with elements \code{phi}
#'   (least-squares starting values for \code{(tau, sigma)}), \code{lower}
#'   (\code{c(0, -Inf)}), and \code{upper}.  Otherwise a list containing:
#'  \item{objective}{Negative log-likelihood.}
#'  \item{fitted}{Fitted covariance matrix \eqn{\Sigma} (same dimensions as \code{S}).}
#'  \item{boundary}{Logical; \code{TRUE} if \code{tau = 0}, indicating no detectable IBR signal.}
#'  \item{gradient}{Gradient with respect to \code{phi} (if \code{gradient = TRUE}).}
#'  \item{hessian}{Hessian matrix with respect to \code{phi} (if \code{hessian = TRUE}).}
#'  \item{gradient_E}{Gradient with respect to \code{E} (if \code{partial = TRUE}).}
#'  \item{partial_E}{Jacobian of \code{gradient_E} with respect to \code{phi} (if \code{partial = TRUE}).}
#'  \item{partial_S}{Jacobian of \code{gradient} with respect to the lower triangle of \code{S} (if \code{partial = TRUE}).}
#'  \item{jacobian_E}{Function for reverse-mode AD through \code{E} (if \code{partial = TRUE}).}
#'  \item{jacobian_S}{Function for reverse-mode AD through \code{S} (if \code{partial = TRUE}).}
#'
#' @examples
#' E <- matrix(c(1.2, 0.3, 0.2,
#'               0.3, 1.5, 0.4,
#'               0.2, 0.4, 1.1), nrow = 3, byrow = TRUE)
#' Sigma <- 0.8 * E + 0.2 * diag(3)
#' set.seed(1)
#' S <- rWishart(1, df = 20, Sigma = Sigma)[, , 1] / 20
#' # tau multiplies the graph covariance; sigma is the LOG nugget variance.
#' value <- wishart_covariance(E, S, phi = c(tau = 0.8, sigma = log(0.2)),
#'                             nu = 20)
#' value$objective  # negative log-likelihood at these values
#' value$fitted     # fitted covariance, tau * E + exp(sigma) * I
#'
#' @export
#' @template wishart-nu
wishart_covariance <- function(E, S, phi, nu,
                               gradient = TRUE,
                               hessian = TRUE,
                               partial = TRUE,
                               nonnegative = TRUE,
                               validate = FALSE)
{
  symm <- function(X) (X + t(X)) / 2

  # Check and coerce the response first, so direct calls accept dist and
  # Matrix responses on the same terms as terradish().
  S <- .prepare_covariance_response(S)
  if (!(is.matrix(E) && is.numeric(E) && all(dim(E) == dim(S))))
    stop("`E` must be a numeric matrix with the dimensions of `S`.", call. = FALSE)
  if (missing(phi))
  {
    if (anyNA(E))
      stop("missing values are not supported")

    E <- symm(E)
    L <- qr.Q(qr(stats::contr.helmert(nrow(E))))
    Ec <- crossprod(L, E %*% L)
    Sc <- crossprod(L, S %*% L)
    I <- diag(ncol(L))
    X <- cbind(c(Ec), c(I))
    y <- c(Sc)
    coef0 <- tryCatch(qr.solve(X, y),
                      error = function(e) c(1, mean(diag(Sc))))
    tau0 <- max(as.numeric(coef0[1]), 1e-6)
    sigma0 <- max(as.numeric(coef0[2]), 1e-6)

    return(list(phi = c("tau" = tau0, "sigma" = log(sigma0)),
                lower = c(0, -Inf),
                upper = c(Inf, Inf)))
  }
  else if (!(is.numeric(phi) && length(phi) == 2L))
    stop("`phi` must hold two values (tau and sigma).", call. = FALSE)

  if (anyNA(E) || anyNA(phi))
    stop("missing values are not supported")
  if (!is.numeric(nu) || length(nu) != 1L || !is.finite(nu) || nu <= 0)
    stop("`nu` must be supplied as one finite positive number.", call. = FALSE)

  E <- symm(E)
  S <- .prepare_covariance_response(S)

  names(phi) <- c("tau", "sigma")
  tau <- phi["tau"]
  sigma <- exp(phi["sigma"])

  stopifnot(tau >= 0)
  nonnegative <- TRUE

  I <- diag(nrow(E))
  Sigma <- tau * E + sigma * I
  # Project out the arbitrary site mean. The lifted inverse also maps all
  # derivatives back to the original site coordinates.
  L <- qr.Q(qr(stats::contr.helmert(nrow(E))))
  SigmaContrast <- crossprod(L, Sigma %*% L)
  A <- L %*% solve(SigmaContrast, t(L))
  ASA <- A %*% S %*% A
  objective <- nu / 2 * (as.numeric(determinant(SigmaContrast, logarithm = TRUE)$modulus) +
                           sum(diag(A %*% S)))
  fitted <- Sigma

  if (gradient || hessian || partial)
  {
    dPhi <- matrix(0, length(phi), 1)
    ddPhi <- matrix(0, length(phi), length(phi))
    ddEdPhi <- matrix(0, length(E), length(phi))
    ddPhidS <- matrix(0, length(phi), sum(lower.tri(S, diag = TRUE)))
    rownames(dPhi) <- colnames(ddPhi) <-
      rownames(ddPhi) <- colnames(ddEdPhi) <-
        rownames(ddPhidS) <- names(phi)

    grad_Sigma <- nu / 2 * (A - ASA)

    dPhi["tau", ] <- sum(E * grad_Sigma)
    dPhi["sigma", ] <- sum(diag(grad_Sigma)) * sigma

    if (hessian || partial)
    {
      dgrad_from_dSigma <- function(B)
      {
        B <- symm(B)
        out <- nu / 2 * (-A %*% B %*% A +
                           A %*% B %*% ASA +
                           ASA %*% B %*% A)
        symm(out)
      }

      dgrad_dtau <- dgrad_from_dSigma(E)
      dgrad_dsigma <- dgrad_from_dSigma(sigma * I)

      ddPhi["tau", "tau"] <- sum(E * dgrad_dtau)
      ddPhi["tau", "sigma"] <- sum(E * dgrad_dsigma)
      ddPhi["sigma", "sigma"] <- sigma * sum(diag(dgrad_dsigma)) + dPhi["sigma", ]
      ddPhi <- ddPhi + t(ddPhi)
      diag(ddPhi) <- diag(ddPhi) / 2

      if (partial)
      {
        dE <- tau * grad_Sigma

        ddEdPhi[, "tau"] <- c(grad_Sigma + tau * dgrad_dtau)
        ddEdPhi[, "sigma"] <- c(tau * dgrad_dsigma)

        ddtaudS <- -nu / 2 * A %*% E %*% A
        ddsigmadS <- -nu / 2 * (A %*% A) * sigma
        ddPhidS["tau", ] <- ddtaudS[lower.tri(ddtaudS, diag = TRUE)]
        ddPhidS["sigma", ] <- ddsigmadS[lower.tri(ddsigmadS, diag = TRUE)]

        jacobian_E <- function(dotdotE)
        {
          U <- symm(dotdotE)
          out <- nu / 2 * tau^2 * (-A %*% U %*% A +
                                     ASA %*% U %*% A +
                                     A %*% U %*% ASA)
          symm(out)
        }

        jacobian_S <- function(dotdotE)
        {
          U <- symm(dotdotE)
          symm(-nu / 2 * tau * A %*% U %*% A)
        }
      }
    }
  }

  if (validate)
  {
    num_gradient <- .numderiv_grad(function(x)
      wishart_covariance(E = E, phi = x, nu = nu, S = S)$objective,
    phi)

    num_hessian <- .numderiv_hessian(function(x)
      wishart_covariance(E = E, phi = x, nu = nu, S = S)$objective,
    phi)

    num_gradient_E <- symm(matrix(.numderiv_grad(function(x)
      wishart_covariance(E = x, phi = phi, nu = nu, S = S)$objective,
    E), nrow(E), ncol(E)))

    num_partial_E <- .numderiv_jacobian(function(x)
      wishart_covariance(E = E, phi = x, nu = nu, S = S)$gradient_E,
    phi)

    num_partial_S <- .numderiv_jacobian(function(x)
      wishart_covariance(E = E, phi = phi, nu = nu, S = .response_for_derivative_probe(x, "wishart_covariance"))$gradient,
    S)[, lower.tri(S, diag = TRUE)]

    num_jacobian_E <- function(X)
      matrix(c(X) %*% .numderiv_jacobian(function(x)
        wishart_covariance(E = x, phi = phi, nu = nu, S = S)$gradient_E,
      E),
      nrow(X), ncol(X))

    num_jacobian_S <- function(X)
      matrix(c(X) %*% .numderiv_jacobian(function(x)
        wishart_covariance(E = E, phi = phi, nu = nu, S = .response_for_derivative_probe(x, "wishart_covariance"))$gradient_E,
      S),
      nrow(X), ncol(X))
  }

  list(objective = c(objective),
       fitted = fitted,
       boundary = nonnegative && tau == 0,
       gradient = if (!gradient) NULL else dPhi,
       hessian = if (!hessian) NULL else ddPhi,
       gradient_E = if (!partial) NULL else dE,
       partial_E = if (!partial) NULL else ddEdPhi,
       partial_S = if (!partial) NULL else ddPhidS,
       jacobian_E = if (!partial) NULL else jacobian_E,
       jacobian_S = if (!partial) NULL else jacobian_S,
       num_gradient = if (!validate) NULL else num_gradient,
       num_hessian = if (!validate) NULL else num_hessian,
       num_gradient_E = if (!validate) NULL else num_gradient_E,
       num_partial_E = if (!validate) NULL else num_partial_E,
       num_partial_S = if (!validate) NULL else num_partial_S,
       num_jacobian_E = if (!validate) NULL else num_jacobian_E,
       num_jacobian_S = if (!validate) NULL else num_jacobian_S)
}
class(wishart_covariance) <- c("terradish_measurement_model",
                               "radish_measurement_model")
