#' Check that a squared-distance response is admissible
#'
#' Tests whether a matrix supplied as the response to
#' \code{\link{generalized_wishart}} has squared-Euclidean geometry. The check
#' evaluates the positive semidefiniteness of the centered Gram matrix implied
#' by the observed response. It does not assess whether the chosen genetic
#' summary is biologically appropriate for a particular study.
#'
#' @param S Numeric square matrix, numeric Matrix object, or dist object. Entries are interpreted as the
#'   \strong{squared-distance response} \eqn{D} that would be supplied to
#'   \code{generalized_wishart}, not as ordinary distances \eqn{d}. If you have
#'   ordinary distances, check \code{S^2} and supply that squared matrix to the
#'   model.
#' @param tol Positive numeric scalar. Relative tolerance used for structural
#'   checks and for classifying negative eigenvalues. An eigenvalue is treated
#'   as numerical zero when it is no smaller than
#'   \eqn{-\mathrm{tol}\,\lambda_{\max}}, where \eqn{\lambda_{\max}} is the largest
#'   eigenvalue of the centered Gram matrix.
#'
#' @details
#' For \eqn{n} sites, the function forms
#'
#' \deqn{B = -\frac{1}{2} H D H, \qquad
#'       H = I - \frac{1}{n} \mathbf{1}\mathbf{1}^{\mathsf T}.}
#'
#' The response is admissible when \eqn{B} is positive semidefinite within the
#' requested tolerance. Symmetry, nonnegative entries, and a zero diagonal are
#' necessary but are not sufficient.
#' Passing this geometry check does not create a Wishart sampling model.
#' Use covariance-derived squared distances with a defensible effective
#' information parameter. \eqn{F_{ST}} ratio estimators have no Wishart
#' degrees of freedom merely because their distance matrix passes the check;
#' consider \code{\link{mlpe}} for those responses.
#'
#' This function checks the matrix that you actually intend to analyze because
#' scaling, transformations, locus aggregation, and missing-data handling can
#' change its geometry. It never applies Cailliez, Lingoes, nearest-Euclidean,
#' or other corrections. Those procedures alter the observed response and may
#' alter its biological interpretation.
#'
#' For an independent check with \pkg{ade4}, note that
#' \code{ade4::is.euclid()} expects ordinary distances and squares them
#' internally. For an already squared response \code{S}, the corresponding call
#' is \code{ade4::is.euclid(as.dist(sqrt(S)))}, not
#' \code{ade4::is.euclid(as.dist(S))}.
#'
#' @return A list with the following elements:
#' \describe{
#' \item{admissible}{Logical. \code{TRUE} when the centered Gram matrix is
#'   positive semidefinite within \code{tol}.}
#' \item{min_eigenvalue}{Smallest eigenvalue of the centered Gram matrix, on
#'   the squared-distance scale of \code{S}.}
#' \item{relative_min_eigenvalue}{The smallest eigenvalue divided by the
#'   largest eigenvalue. Values close to zero from below usually reflect
#'   numerical rounding; materially negative values indicate incompatibility.}
#' \item{n_negative}{Number of eigenvalues below the scaled negative
#'   tolerance.}
#' \item{tolerance}{The relative tolerance supplied in \code{tol}.}
#' \item{eigenvalue_threshold}{The absolute negative-eigenvalue magnitude used
#'   for the decision, equal to \code{tol * max_eigenvalue}.}
#' \item{max_eigenvalue}{Largest eigenvalue of the centered Gram matrix.}
#' \item{n_sites}{Number of rows and columns in \code{S}.}
#' }
#'
#' @seealso \code{\link{generalized_wishart}},
#'   \code{\link{wishart_covariance}}, \code{\link{mlpe}}
#'
#' @family genetic responses
#'
#' @examples
#' # Squared Euclidean distances from known coordinates are admissible.
#' xy <- matrix(c(0, 0,
#'                1, 0,
#'                0, 1,
#'                1, 1), ncol = 2, byrow = TRUE)
#' D <- as.matrix(dist(xy))^2
#' check_distance_response(D)
#'
#' # Symmetry and a zero diagonal alone are not sufficient.
#' bad <- matrix(c(0, 1, 1,
#'                 1, 0, 9,
#'                 1, 9, 0), nrow = 3, byrow = TRUE)
#' check_distance_response(bad)$admissible
#'
#' @export
check_distance_response <- function(S, tol = 1e-7)
{
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
    stop("`tol` must be one positive, finite number.", call. = FALSE)
  if (inherits(S, c("dist", "Matrix"))) S <- as.matrix(S)
  if (!is.matrix(S))
    stop("`S` must be a numeric square matrix containing squared distances.",
         call. = FALSE)
  if (!is.numeric(S))
    stop("`S` must be numeric.", call. = FALSE)
  if (length(dim(S)) != 2L || nrow(S) != ncol(S))
    stop("`S` must be square.", call. = FALSE)
  if (nrow(S) < 2L)
    stop("`S` must contain at least two sites.", call. = FALSE)
  if (any(!is.finite(S)))
    stop("`S` must contain only finite values.", call. = FALSE)

  response_scale <- max(abs(S))
  structural_scale <- max(response_scale, .Machine$double.eps)
  structural_threshold <- tol * structural_scale

  max_asymmetry <- max(abs(S - t(S)))
  if (max_asymmetry > structural_threshold)
    stop("`S` must be symmetric within the requested tolerance; maximum ",
         "asymmetry is ", format(max_asymmetry, digits = 5), ".",
         call. = FALSE)

  max_diagonal <- max(abs(diag(S)))
  if (max_diagonal > structural_threshold)
    stop("`S` must have a zero diagonal within the requested tolerance; ",
         "maximum absolute diagonal entry is ",
         format(max_diagonal, digits = 5), ".", call. = FALSE)

  min_entry <- min(S)
  if (min_entry < -structural_threshold)
    stop("`S` must be nonnegative within the requested tolerance; minimum ",
         "entry is ", format(min_entry, digits = 5), ".", call. = FALSE)

  # Remove only numerical-scale structural deviations before the geometry test.
  D <- (S + t(S)) / 2
  diag(D) <- 0
  D[D < 0] <- 0

  n <- nrow(D)
  H <- diag(n) - matrix(1 / n, nrow = n, ncol = n)
  B <- -0.5 * H %*% D %*% H
  B <- (B + t(B)) / 2
  eigenvalues <- eigen(B, symmetric = TRUE, only.values = TRUE)$values

  max_eigenvalue <- max(eigenvalues)
  eigenvalue_threshold <- tol * max(max_eigenvalue, 0)
  min_eigenvalue <- min(eigenvalues)
  relative_min_eigenvalue <- if (max_eigenvalue > 0)
    min_eigenvalue / max_eigenvalue
  else
    0
  n_negative <- sum(eigenvalues < -eigenvalue_threshold)

  list(
    admissible = n_negative == 0L,
    min_eigenvalue = min_eigenvalue,
    relative_min_eigenvalue = relative_min_eigenvalue,
    n_negative = n_negative,
    tolerance = tol,
    eigenvalue_threshold = eigenvalue_threshold,
    max_eigenvalue = max_eigenvalue,
    n_sites = n
  )
}

# A matrix can retain attributes after editing. Reuse an earlier check only
# while the entries still match the snapshot that was checked.
.response_is_checked <- function(S, family, tol)
{
  check <- attr(S, "terradish_response_check", exact = TRUE)
  is.list(check) && identical(check$family, family) &&
    identical(check$tolerance, tol) && identical(dim(S), dim(check$values)) &&
    isTRUE(all(S == check$values))
}

.mark_response_checked <- function(S, family, tol)
{
  attr(S, "terradish_response_check") <- list(
    family = family, tolerance = tol, values = S
  )
  S
}

.response_without_check <- function(S)
{
  attr(S, "terradish_response_check") <- NULL
  attr(S, "terradish_gw_response_check") <- NULL
  S
}

.numeric_response_matrix <- function(S, tol, n = NULL)
{
  if (inherits(S, "dist"))
  {
    labelled <- !is.null(attr(S, "Labels", exact = TRUE))
    S <- as.matrix(S)
    if (!labelled) dimnames(S) <- NULL
  }
  if (inherits(S, "Matrix")) S <- as.matrix(S)
  if (!is.matrix(S) || !is.numeric(S) || nrow(S) < 2L || nrow(S) != ncol(S))
    stop("The response must be a numeric square matrix with at least two sites.",
         call. = FALSE)
  if (!is.null(n) && nrow(S) != n)
    stop("The response dimensions must match the number of focal sites.", call. = FALSE)
  if (any(!is.finite(S)))
    stop("The response must contain only finite values.", call. = FALSE)
  asymmetry <- max(abs(S - t(S)))
  if (asymmetry > tol * max(abs(S), .Machine$double.eps))
    stop("The response must be symmetric. Maximum asymmetry is ",
         format(asymmetry, digits = 5), ".", call. = FALSE)
  S
}

.prepare_gaussian_response <- function(S, tol = 1e-7)
{
  family <- "gaussian_distance"
  if (.response_is_checked(S, family, tol)) return(S)
  S <- .numeric_response_matrix(.response_without_check(S), tol)
  .mark_response_checked(S, family, tol)
}

.prepare_gw_response <- function(S, tol = 1e-7)
{
  family <- "generalized_wishart_distance"
  if (.response_is_checked(S, family, tol)) return(S)
  S <- .response_without_check(S)
  checked <- check_distance_response(S, tol = tol)
  if (!isTRUE(checked$admissible))
  {
    stop(
      "The generalized-Wishart response is not squared Euclidean. Its centered ",
      "Gram matrix has ", checked$n_negative, " eigenvalue(s) below the ",
      "scaled tolerance. The minimum relative eigenvalue is ",
      format(checked$relative_min_eigenvalue, digits = 5), ". Use ",
      "check_distance_response(S) for diagnostics or choose an admissible ",
      "response for this likelihood.",
      call. = FALSE
    )
  }

  # The check accepts dist and Matrix responses; continue with a base matrix.
  S <- .numeric_response_matrix(S, tol)
  S <- (S + t(S)) / 2
  diag(S) <- 0
  S[S < 0] <- 0
  .mark_response_checked(S, family, tol)
}

.prepare_covariance_response <- function(S, tol = 1e-7)
{
  family <- "wishart_covariance"
  if (.response_is_checked(S, family, tol)) return(S)
  S <- .numeric_response_matrix(.response_without_check(S), tol)
  S <- (S + t(S)) / 2
  # Center on both site dimensions. The fitted likelihood uses site contrasts.
  means <- rowMeans(S)
  centered <- S - outer(means, means, "+") + mean(means)
  values <- eigen(centered, symmetric = TRUE, only.values = TRUE)$values
  if (min(values) < -tol * max(abs(values), .Machine$double.eps))
    stop("The Wishart covariance response must be positive semidefinite on site ",
         "contrasts. Minimum contrast eigenvalue is ", format(min(values), digits = 5),
         ".", call. = FALSE)
  .mark_response_checked(S, family, tol)
}

# Numerical derivative probes vary one matrix entry at a time. Evaluate
# those local directions on the same symmetric extension as the likelihood.
.response_for_derivative_probe <- function(S, family)
{
  if (family == "gaussian_distance")
    S[upper.tri(S)] <- t(S)[upper.tri(S)]
  else
  {
    S <- (S + t(S)) / 2
    if (family == "generalized_wishart_distance") diag(S) <- 0
  }
  .mark_response_checked(.response_without_check(S), family, 1e-7)
}

.validate_measurement_response <- function(measurement_model, S, tol = 1e-7, graph = NULL)
{
  n <- if (!is.null(graph)) length(graph$demes)
  family <- .terradish_measurement_family(.terradish_measurement_model_name(measurement_model))
  if (!.response_is_checked(S, family, tol))
    S <- .numeric_response_matrix(S, tol, n)
  else if (!is.null(n) && nrow(S) != n)
    stop("The response dimensions must match the number of focal sites.", call. = FALSE)

  ids <- .matrix_site_ids(S, "Response")
  expected <- graph$site_ids
  .check_site_order(expected, ids, "Response")
  measurement_ids <- attr(measurement_model, "site_ids", exact = TRUE)
  .check_site_order(expected, measurement_ids, "Measurement covariate")
  .check_site_order(ids, measurement_ids, "Measurement covariate")

  if (identical(family, "generalized_wishart_distance"))
    return(.prepare_gw_response(S, tol = tol))
  if (identical(family, "wishart_covariance"))
    return(.prepare_covariance_response(S, tol = tol))
  if (identical(family, "gaussian_distance"))
    return(.prepare_gaussian_response(S, tol = tol))
  S
}
