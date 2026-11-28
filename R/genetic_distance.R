# Simulation and benchmarking utilities. The genetic covariance/distance helpers
# (cov_from_biallelic, cov_from_genetic_data, fst_from_biallelic, dist_from_cov,
# dist_from_biallelic) moved to the landgraph package and are re-exported via
# R/reexports.R; the functions below still call them through terradish's namespace.

# Draw on the positive-variance subspace when the scale is rank deficient.
# This retains the zero-variance directions without adding a nugget.
.wishart_draw_plan <- function(Sigma, nu)
{
  if (!is.numeric(nu) || length(nu) != 1L || !is.finite(nu) || nu <= 0)
    stop("Wishart simulation requires finite, positive degrees of freedom.", call. = FALSE)
  if (any(!is.finite(Sigma)))
    stop("The Wishart simulation scale must be finite.", call. = FALSE)
  Sigma <- (Sigma + t(Sigma)) / 2
  eig <- eigen(Sigma, symmetric = TRUE)
  tol <- 100 * .Machine$double.eps * nrow(Sigma) * max(abs(eig$values))
  if (any(eig$values < -tol))
    stop("The Wishart simulation scale must be positive semidefinite.", call. = FALSE)
  positive <- eig$values > tol
  rank <- sum(positive)
  if (!rank || nu < rank)
    stop("Wishart simulation needs positive variance and nu at least the rank of its scale matrix (",
         rank, ").", call. = FALSE)
  if (rank == nrow(Sigma))
    list(sigma = Sigma, basis = NULL, nu = nu)
  else
    list(sigma = diag(eig$values[positive], nrow = rank),
         basis = eig$vectors[, positive, drop = FALSE], nu = nu)
}

.wishart_draw <- function(plan)
{
  value <- rWishart(1L, df = plan$nu, Sigma = plan$sigma)[, , 1L] / plan$nu
  if (is.null(plan$basis)) value else plan$basis %*% value %*% t(plan$basis)
}

#' Simulate genetic covariance matrices from a known conductance surface
#'
#' Simulates one or more covariance response matrices from a known
#' conductance-resistance relationship, using the same Wishart covariance model
#' fitted by \code{\link{wishart_covariance}}.
#'
#' @param theta Conductance parameters. May be supplied as a numeric vector or
#'   a one-row matrix. If unnamed, values are matched in the order implied by
#'   \code{formula}. Gaussian \code{sigma.<layer>} parameters use the map
#'   units reported by \code{coef()}; conversion to optimizer units is internal.
#' @param formula Model formula specifying the conductance covariates. The left
#'   hand side, if supplied, is ignored.
#' @param data A \code{\link{conductance_surface}} object.
#' @param conductance_model Conductance-model factory, such as
#'   \code{\link{loglinear_conductance}}.
#' @param tau Nonnegative scaling applied to the conductance-implied covariance
#'   matrix, on the same scale as the fitted Wishart \code{tau}.
#' @param sigma Nonnegative nugget variance added to the diagonal, on its
#'   natural (variance) scale. This differs from the fitted \code{sigma}
#'   reported for \code{\link{wishart_covariance}} and
#'   \code{\link{generalized_wishart}}, which is the logarithm of the nugget
#'   variance. To simulate from a fitted model, pass \code{exp()} of the
#'   fitted \code{sigma}.
#' @param nu Effective Wishart degrees of freedom: controls the amount of
#'   sampling noise in the simulated covariance: larger \code{nu} gives tighter
#'   draws around \code{Sigma}. This is a model assumption, not a marker
#'   count or an estimate of information from biological data. Examine a range
#'   of plausible values. The simulation requires
#'   \code{nu} to be at least the rank of the scale matrix, its number of
#'   positive eigenvalues. A rank-deficient scale is simulated only in the
#'   directions with positive variance. See
#'   \code{\link{wishart_covariance}} for how \code{nu} propagates into
#'   estimation (it scales standard errors and model-selection statistics but
#'   not point estimates).
#' @param nsim Number of covariance matrices to simulate.
#' @param seed Optional random seed.
#' @param cores Number of cores passed to \code{\link{terradish_distance}}.
#'
#' @details
#' The helper first computes the conductance-implied covariance matrix
#' \code{E(theta)} from the supplied resistance surface. It then forms
#' \code{Sigma = tau * E(theta) + sigma * I} and simulates
#' \code{S ~ Wishart(nu, Sigma) / nu}. This makes the returned covariance
#' matrices directly compatible with \code{\link{wishart_covariance}}.
#' These results are internal to the assumed model. Simulating and fitting
#' at the same incorrect \code{nu} cannot reveal that error. Use
#' \code{\link{covariance_response_power}} with different \code{nu} and
#' \code{nu_fit} to examine its effect on coverage.
#'
#' @return A list containing:
#' \item{covariance}{A covariance matrix if \code{nsim = 1}, otherwise a
#'   three-dimensional array of simulated covariance matrices.}
#' \item{Sigma}{The covariance matrix used as the Wishart scale matrix after
#'   applying \code{tau} and \code{sigma}.}
#' \item{E}{The conductance-implied covariance matrix returned by
#'   \code{\link{terradish_distance}(covariance = TRUE)}.}
#' \item{theta}{The validated conductance parameter matrix used for simulation.}
#' \item{tau}{The supplied \code{tau}.}
#' \item{sigma}{The supplied \code{sigma} (nugget variance, natural scale).}
#' \item{nu}{The supplied \code{nu}.}
#'
#' @seealso \code{\link{covariance_response_power}},
#'   \code{\link{wishart_covariance}}
#'
#' @family simulation and study design
#'
#' @examples
#' r1 <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3, ymin = 0,
#'                   ymax = 3, vals = 1:9)
#' r2 <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3, ymin = 0,
#'                   ymax = 3, vals = c(9, 1, 4, 3, 8, 2, 5, 7, 6))
#' covariates <- c(r1, r2)
#' names(covariates) <- c("x1", "x2")
#' pts <- terra::vect(matrix(c(0.5, 0.5,
#'                            1.5, 1.5,
#'                            2.5, 2.5), ncol = 2, byrow = TRUE),
#'                    type = "points")
#' surface <- conductance_surface(covariates, pts, directions = 4)
#' sim <- simulate_covariance_response(
#'   theta = c(x1 = 0.3, x2 = -0.2),
#'   formula = ~ x1 + x2,
#'   data = surface,
#'   tau = 0.8,
#'   sigma = 0.5,
#'   nu = 20,
#'   seed = 1
#' )
#' sim$covariance
#'
#' @export
simulate_covariance_response <- function(theta,
                                         formula,
                                         data,
                                         conductance_model = loglinear_conductance,
                                         tau = 1,
                                         sigma = 0,
                                         nu,
                                         nsim = 1,
                                         seed = NULL,
                                         cores = 1L)
{
  stopifnot(inherits(data, c("terradish_graph", "radish_graph")))
  stopifnot(is.numeric(tau), length(tau) == 1L, is.finite(tau), tau >= 0)
  stopifnot(is.numeric(sigma), length(sigma) == 1L, is.finite(sigma), sigma >= 0)
  stopifnot(is.numeric(nu), length(nu) == 1L, is.finite(nu), nu > 0)
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) ||
      nsim < 1L || nsim > .Machine$integer.max || nsim != as.integer(nsim))
    stop("nsim must be a positive integer.", call. = FALSE)
  stopifnot(length(cores) == 1L, is.numeric(cores), cores >= 1)

  model_formula <- .terradish_rhs(formula)
  if (is.null(dim(theta)))
    theta <- matrix(theta, nrow = 1L, dimnames = list(NULL, names(theta)))
  if (!is.matrix(theta) || nrow(theta) != 1L)
    stop("Supply one numeric vector or one row of conductance parameters.", call. = FALSE)

  distances <- terradish_distance(
    theta = theta, formula = model_formula, data = data,
    conductance_model = conductance_model, covariance = TRUE, cores = cores)
  if (distances$status$status[1L] != "OK")
    stop("Cannot simulate the covariance response. ", distances$status$reason[1L],
         call. = FALSE)
  theta <- as.matrix(distances$theta)
  E <- distances$covariance[, , 1L]

  if (!is.null(seed)) set.seed(seed)

  Sigma <- tau * E + sigma * diag(nrow(E))
  plan <- .wishart_draw_plan(Sigma, nu)
  covariance <- array(NA_real_, dim = c(nrow(E), ncol(E), as.integer(nsim)),
                      dimnames = list(rownames(E), colnames(E), NULL))
  for (i in seq_len(as.integer(nsim)))
    covariance[, , i] <- .wishart_draw(plan)

  list(
    covariance = if (as.integer(nsim) == 1L) covariance[, , 1] else covariance,
    Sigma = Sigma,
    E = E,
    theta = theta,
    tau = tau,
    sigma = sigma,
    nu = nu
  )
}
