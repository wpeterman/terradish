#' Peak location and peak support for spline conductance terms
#'
#' Looks for a single interior maximum in each smooth term of a
#' \code{\link{smooth_loglinear_conductance}} fit, and checks whether that
#' peak persists across draws from the coefficient uncertainty.
#' \code{summary()} calls this function with its defaults, so most users read
#' the result as \code{summary(fit)$spline_peak}.
#'
#' @param fit A fitted model from \code{\link{terradish}} whose conductance
#'   model is \code{\link{smooth_loglinear_conductance}}.
#' @param term Optional character vector of smooth terms to summarize, given
#'   either as the term label (for example \code{"s(elevation, df = 4)"}) or as
#'   the covariate name (\code{"elevation"}). The default \code{NULL}
#'   summarizes every smooth term.
#' @param n_draws Number of draws from the approximate sampling distribution
#'   of the conductance coefficients. The default, 500, estimates the draw
#'   fraction to within about one percentage point near 0.95.
#' @param level Fraction of draws that must show a unique interior maximum
#'   before the peak counts as supported. The default is 0.95.
#' @param range Covariate range that the evaluation grid spans.
#'   \code{"focal"} (the default) spans the covariate values at the focal
#'   sites, the range that \code{summary(fit)$spline_monotonicity} uses.
#'   \code{"raster"} spans the \code{probs} quantiles of the covariate over
#'   all active cells of the graph and needs \code{data}.
#' @param probs Two increasing probabilities giving the lower and upper
#'   covariate quantiles for \code{range = "raster"}. The default
#'   \code{c(0.05, 0.95)} trims the sparsely sampled tails of the raster.
#'   Ignored when \code{range = "focal"}.
#' @param data The \code{terradish_graph} the model was fitted to. Needed only
#'   for \code{range = "raster"}; the function stops if it is a different
#'   graph.
#' @param seed Optional seed for the coefficient draws. When supplied, the
#'   function calls \code{set.seed(seed)} first, so the same seed gives the
#'   same draws. With the default \code{NULL}, the draws continue the current
#'   random-number stream, so \code{peak_draw_fraction} varies slightly from
#'   call to call; call \code{set.seed()} first for reproducible output. Either
#'   way the function advances the stream and does not restore its earlier
#'   state. \code{summary()} passes its own \code{seed} argument, which
#'   defaults to \code{NULL}.
#'
#' @details
#' Each smooth term is evaluated on a grid of 201 equally spaced covariate
#' values across the chosen range. The fitted curve is the term's partial
#' effect on log conductance, with every other term held fixed, and its first
#' derivative is computed exactly from the spline pieces.
#'
#' A curve has an \emph{interior peak} when its first derivative goes from
#' positive at one grid value to negative at the next exactly once (slopes
#' within \eqn{10^{-10}} of zero count as neither) and its largest value is
#' not at either end of the grid. \code{peak_location} is the grid value where
#' the fitted curve is largest, so it is accurate to one grid step.
#'
#' To measure support, the function draws \code{n_draws} coefficient vectors
#' from a multivariate normal distribution with mean \code{coef(fit)} and
#' covariance \code{vcov(fit)}, and applies the same interior-peak rule to the
#' curve from each draw. \code{peak_draw_fraction} is the fraction of draws
#' with a unique interior maximum, and a peak is \emph{supported} when the
#' fitted curve has one and \code{peak_draw_fraction} is at least
#' \code{level}. \code{peak_interval_lower} and \code{peak_interval_upper}
#' are the 2.5 and 97.5 percent quantiles of the covariate value that
#' maximizes each draw's curve, counting draws whose maximum falls at an end
#' of the grid. A wide interval, or one that reaches an end of the grid,
#' means the location of the peak is poorly determined even when its
#' existence is supported.
#'
#' The draws rely on the normal approximation behind \code{vcov(fit)}, and
#' they hold the spline basis and, for Wishart likelihoods, \code{nu}
#' fixed. A smaller \code{nu} widens the draws and lowers the draw fraction.
#' When \code{vcov(fit)} is unavailable or not positive definite, the
#' function returns the fitted-curve columns, sets the draw columns to
#' \code{NA}, and says why in a message.
#'
#' A supported peak is a property of the fitted association between the
#' covariate and conductance within the evaluated range. It is not evidence
#' of a habitat optimum, and it says nothing about the curve outside that
#' range.
#'
#' @return A data frame with one row per smooth term and columns:
#'   \item{term, variable}{The smooth term label and its covariate.}
#'   \item{range, lower, upper}{The range setting and the covariate values at
#'     the ends of the grid, in the units of the raster layer.}
#'   \item{interior_peak}{\code{TRUE} when the fitted curve has a unique
#'     interior maximum.}
#'   \item{peak_location}{Covariate value at the fitted maximum, or \code{NA}
#'     when \code{interior_peak} is \code{FALSE}.}
#'   \item{n_draws}{Number of coefficient draws used.}
#'   \item{peak_draw_fraction}{Fraction of draws whose curve has a unique
#'     interior maximum.}
#'   \item{peak_supported}{\code{interior_peak} and
#'     \code{peak_draw_fraction >= level}. \code{NA} when the draws are
#'     unavailable and the fitted curve has an interior peak.}
#'   \item{peak_interval_lower, peak_interval_upper}{2.5 and 97.5 percent
#'     quantiles of the maximizing covariate value across draws.}
#'   The data frame carries attributes \code{level}, and \code{status} when
#'   the draws were unavailable.
#'
#' @seealso \code{\link{smooth_loglinear_conductance}} for the model,
#'   \code{\link{terradish_methods}} for \code{summary()}, and
#'   \code{vignette("v06-spline-conductance", package = "terradish")} for a
#'   worked example.
#'
#' @family inference and model comparison
#'
#' @examples
#' \donttest{
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' names(covariates) <- c("altitude", "forestcover")
#' covariates <- scale_covariates(covariates)
#' coords <- terra::unwrap(melip.coords)
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' surface <- conductance_surface(covariates, coords[keep])
#' Fst <- melip.Fst[keep, keep]
#'
#' fit <- terradish(Fst ~ forestcover + s(altitude, df = 3), data = surface,
#'                  conductance_model = smooth_loglinear_conductance,
#'                  measurement_model = mlpe)
#' spline_peak_summary(fit, seed = 1)
#'
#' # Evaluate between the 5th and 95th percentiles over the whole raster.
#' spline_peak_summary(fit, range = "raster", data = surface, seed = 1)
#' }
#' @export
spline_peak_summary <- function(fit, term = NULL, n_draws = 500L, level = 0.95,
                                range = c("focal", "raster"),
                                probs = c(0.05, 0.95), data = NULL,
                                seed = NULL)
{
  if (!inherits(fit, c("terradish", "radish")))
    stop("`fit` must be a fitted model from terradish().", call. = FALSE)
  range <- match.arg(range)
  if (!is.numeric(n_draws) || length(n_draws) != 1L || !is.finite(n_draws) ||
      n_draws < 1 || n_draws != round(n_draws))
    stop("`n_draws` must be one positive whole number.", call. = FALSE)
  n_draws <- as.integer(n_draws)
  .confidence_level(level, "`level`")
  if (!is.numeric(probs) || length(probs) != 2L || anyNA(probs) ||
      any(probs < 0 | probs > 1) || probs[1L] >= probs[2L])
    stop("`probs` must be two increasing probabilities between zero and one.",
         call. = FALSE)
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed)))
    stop("`seed` must be NULL or one finite number.", call. = FALSE)

  .terradish_require_submodels(fit, "spline_peak_summary()")
  model <- fit$submodels$f_internal
  if (is.null(model)) model <- fit$submodels$f
  specs <- attr(model, "smooth_loglinear_info", exact = TRUE)$smooth_specs
  if (!length(specs))
    stop("`fit` has no smooth terms; spline_peak_summary() needs a ",
         "smooth_loglinear_conductance() fit.", call. = FALSE)
  theta <- coef(fit)
  if (!length(theta))
    stop("`fit` has no estimated conductance coefficients.", call. = FALSE)
  specs <- .spline_peak_select_terms(specs, term)

  if (identical(range, "raster"))
  {
    if (is.null(data))
      stop("`range = \"raster\"` needs the graph used for the fit; pass it as `data`.",
           call. = FALSE)
    if (!inherits(data, c("terradish_graph", "radish_graph")))
      stop("`data` must be the terradish_graph used for the fit.", call. = FALSE)
    stored <- fit$comparison$graph
    if (!is.null(stored) && !identical(unname(stored), .graph_fingerprint(data)))
      stop("`data` is not the graph this model was fitted to.", call. = FALSE)
  }

  # One grid, value basis, and slope basis per term.
  pieces <- lapply(specs, function(spec)
  {
    limits <- .spline_peak_limits(spec, fit, range, probs, data)
    grid <- seq(limits[1L], limits[2L], length.out = 201L)
    basis <- .spline_term_basis_with_slope(spec, grid)
    columns <- match(spec$columns, names(theta))
    if (anyNA(columns))
      stop("The coefficients of smooth term ", spec$label, " are missing from coef(fit).",
           call. = FALSE)
    list(spec = spec, limits = limits, grid = grid, value = basis$value,
         slope = basis$slope, columns = columns)
  })

  # Draws from N(coef, vcov) for the whole coefficient vector, built as
  # theta + Z %*% chol(V) so that a given seed reproduces earlier analyses.
  draws <- NULL
  status <- NULL
  V <- tryCatch(vcov(fit), error = function(e) e)
  R <- if (inherits(V, "error")) V else if (!all(is.finite(V)))
    simpleError("its entries are not all finite") else
    tryCatch(chol(V), error = function(e) simpleError("it is not positive definite"))
  if (inherits(R, "error"))
  {
    status <- paste0("vcov(fit) is unavailable for draws because ",
                     conditionMessage(R), ".")
    message("spline_peak_summary(): ", status,
            " Draw-based columns are NA.")
  }
  else
  {
    if (!is.null(seed)) set.seed(seed)
    draws <- sweep(matrix(stats::rnorm(n_draws * length(theta)), n_draws,
                          length(theta)) %*% R, 2L, theta, "+")
  }

  rows <- lapply(pieces, function(p)
  {
    fitted <- .spline_peak_rule(p$value %*% theta[p$columns],
                                p$slope %*% theta[p$columns])
    interior <- fitted$interior[1L]
    out <- data.frame(term = p$spec$label, variable = p$spec$variable,
      range = range, lower = p$limits[1L], upper = p$limits[2L],
      interior_peak = interior,
      peak_location = if (interior) p$grid[fitted$imax[1L]] else NA_real_,
      n_draws = if (is.null(draws)) NA_integer_ else n_draws,
      peak_draw_fraction = NA_real_, peak_supported = NA,
      peak_interval_lower = NA_real_, peak_interval_upper = NA_real_,
      stringsAsFactors = FALSE)
    if (!is.null(draws))
    {
      coefficients <- t(draws[, p$columns, drop = FALSE])
      shape <- .spline_peak_rule(p$value %*% coefficients, p$slope %*% coefficients)
      out$peak_draw_fraction <- mean(shape$interior)
      interval <- stats::quantile(p$grid[shape$imax], c(0.025, 0.975), names = FALSE)
      out$peak_interval_lower <- interval[1L]
      out$peak_interval_upper <- interval[2L]
    }
    out$peak_supported <- interior & (out$peak_draw_fraction >= level)
    out
  })
  out <- do.call(rbind, rows)
  attr(out, "level") <- level
  if (!is.null(status)) attr(out, "status") <- status
  out
}

# Select smooth terms by label or covariate name.
.spline_peak_select_terms <- function(specs, term)
{
  if (is.null(term)) return(specs)
  if (!is.character(term) || !length(term) || anyNA(term))
    stop("`term` must be NULL or a character vector of smooth terms.", call. = FALSE)
  labels <- vapply(specs, `[[`, character(1), "label")
  variables <- vapply(specs, `[[`, character(1), "variable")
  keep <- labels %in% term | variables %in% term
  unknown <- setdiff(term, c(labels, variables))
  if (length(unknown))
    stop("Unknown smooth term: ", paste(unknown, collapse = ", "),
         ". Available: ", paste(labels, collapse = ", "), ".", call. = FALSE)
  specs[keep]
}

# Ends of the evaluation grid for one smooth term.
.spline_peak_limits <- function(spec, fit, range, probs, data)
{
  if (identical(range, "raster"))
  {
    values <- data$x[[spec$variable]]
    if (is.null(values))
      stop("Covariate ", spec$variable, " is not a layer of `data`.", call. = FALSE)
    return(stats::quantile(values, probs, names = FALSE))
  }
  # The focal range is the one the stored monotonicity summary used.
  shape <- fit$spline_monotonicity
  row <- if (is.null(shape)) integer() else which(shape$term == spec$label)
  if (length(row) == 1L)
    return(c(shape$lower[row], shape$upper[row]))
  if (!is.null(data))
    return(range(data$x[data$demes, spec$variable], finite = TRUE))
  stop("This fit does not record the focal-site range of ", spec$label,
       "; pass the fitted graph as `data`.", call. = FALSE)
}

# Values and exact first derivatives of a smooth term's basis on a grid.
# Each basis column is a polynomial between consecutive knots (cubic for
# natural splines, linear beyond their boundary knots), so the polynomial
# fitted through degree + 1 points of each piece is exact, and so is its
# derivative.
.spline_term_basis_with_slope <- function(spec, grid)
{
  evaluate <- function(z)
    .smooth_loglinear_basis(spec$label, stats::setNames(data.frame(z), spec$variable),
                            spec$df, spec$basis, spec$degree, spec$intercept,
                            parent.frame(), spec)
  degree <- if (identical(spec$basis, "ns")) 3L else as.integer(spec$degree)
  value <- evaluate(grid)
  breaks <- sort(unique(c(spec$Boundary.knots, spec$knots)))
  piece <- findInterval(grid, breaks, rightmost.closed = TRUE)
  slope <- matrix(0, length(grid), ncol(value), dimnames = list(NULL, colnames(value)))
  nodes <- seq(0, 1, length.out = degree + 1L)
  for (j in unique(piece))
  {
    at <- which(piece == j)
    a <- if (j == 0L) min(grid[at]) else breaks[j]
    b <- if (j >= length(breaks)) max(grid[at]) else breaks[j + 1L]
    if (!(b > a)) b <- a + max(1, abs(a)) * 1e-3
    coefficients <- qr.solve(outer(nodes, 0:degree, `^`), evaluate(a + (b - a) * nodes))
    u <- (grid[at] - a) / (b - a)
    derivative <- coefficients[-1L, , drop = FALSE] * seq_len(degree)
    slope[at, ] <- (outer(u, 0:(degree - 1L), `^`) %*% derivative) / (b - a)
  }
  list(value = value, slope = slope)
}

# The interior-peak rule for one or more curves stored as columns.
.spline_peak_rule <- function(value, slope, tolerance = 1e-10)
{
  value <- as.matrix(value)
  slope <- as.matrix(slope)
  n <- nrow(value)
  changes <- colSums(slope[-n, , drop = FALSE] > tolerance &
                     slope[-1L, , drop = FALSE] < -tolerance)
  imax <- max.col(t(value), ties.method = "first")
  list(interior = changes == 1L & imax > 1L & imax < n, imax = imax)
}
