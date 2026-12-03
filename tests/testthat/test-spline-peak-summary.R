# Small graph whose true log conductance is 0.5 x + curvature * x^2, observed
# through a Wishart covariance with large nu. A negative curvature gives a
# peak at x = 0.125; zero curvature gives a monotone increase.
peak_fixture <- function(curvature) {
  r <- terra::rast(nrows = 8, ncols = 8, xmin = 0, xmax = 16, ymin = 0, ymax = 16,
                   crs = "EPSG:32617")
  x <- rep(seq(-1, 1, length.out = 8), times = 8) +
    rep(seq(-0.3, 0.3, length.out = 8), each = 8)
  rasters <- c(terra::setValues(r, x), terra::setValues(r, x^2))
  names(rasters) <- c("x", "x2")
  cells <- c(1, 4, 8, 11, 14, 19, 22, 27, 30, 35, 38, 43, 46, 51, 54, 57, 60, 64)
  graph <- conductance_surface(rasters, terra::xyFromCell(r, cells), directions = 4)
  theta <- c(x = 0.5, x2 = curvature)
  E <- terradish_distance(matrix(theta, 1, dimnames = list(NULL, names(theta))),
                          ~ x + x2, graph, covariance = TRUE)$covariance[, , 1L]
  S <- 2 * E + 0.05 * diag(length(cells))
  fit <- terradish(S ~ s(x, df = 3), graph, conductance_model = smooth_loglinear_conductance,
                   measurement_model = wishart_covariance, nu = 1000)
  list(graph = graph, fit = fit)
}

test_that("the peak rule needs one interior maximum with a positive-to-negative slope change", {
  grid <- seq(-1, 1, length.out = 201)
  # The peak sits between grid points, as a fitted curve's peak almost surely does.
  curves <- cbind(peak = -(grid - 0.203)^2, rising = grid, edge = -(grid - 1)^2,
                  two_peaks = cos(3 * pi * grid))
  slopes <- cbind(-2 * (grid - 0.203), rep(1, 201), -2 * (grid - 1), -3 * pi * sin(3 * pi * grid))
  rule <- .spline_peak_rule(curves, slopes)
  expect_identical(unname(rule$interior), c(TRUE, FALSE, FALSE, FALSE))
  expect_equal(grid[rule$imax[1]], 0.2)
})

test_that("spline slopes are exact derivatives of the fitted basis", {
  x <- data.frame(z = seq(-2, 3, length.out = 40))
  for (basis in c("ns", "bs")) {
    model <- smooth_loglinear_conductance(~ s(z, df = 4), x, basis = basis)
    spec <- attr(model, "smooth_loglinear_info")$smooth_specs[[1]]
    grid <- seq(-1.5, 2.5, length.out = 61)
    exact <- .spline_term_basis_with_slope(spec, grid)
    h <- 1e-5
    numeric_slope <- (.spline_term_basis_with_slope(spec, grid + h)$value -
                      .spline_term_basis_with_slope(spec, grid - h)$value) / (2 * h)
    expect_equal(as.vector(exact$slope), as.vector(numeric_slope), tolerance = 1e-7)
  }
})

test_that("spline_peak_summary() finds a supported interior peak and rejects a monotone curve", {
  peaked <- peak_fixture(-2)
  monotone <- peak_fixture(0)
  expect_equal(peaked$fit$convergence$code, 0L)
  expect_equal(monotone$fit$convergence$code, 0L)

  p <- spline_peak_summary(peaked$fit, seed = 1)
  expect_true(p$interior_peak)
  # The true peak is at 0.125; the 3-df spline places it close by.
  expect_lt(abs(p$peak_location - 0.125), 0.05)
  expect_equal(p$peak_draw_fraction, 1)
  expect_true(p$peak_supported)
  expect_true(p$peak_interval_lower <= p$peak_location &&
                p$peak_location <= p$peak_interval_upper)
  expect_identical(attr(p, "level"), 0.95)

  m <- spline_peak_summary(monotone$fit, seed = 1)
  expect_false(m$interior_peak)
  expect_true(is.na(m$peak_location))
  expect_lt(m$peak_draw_fraction, 0.05)
  expect_false(m$peak_supported)
  # A rising curve peaks at the upper end of the grid in nearly every draw.
  expect_equal(m$peak_interval_upper, m$upper)

  # The same seed gives the same draws. summary() passes its seed through;
  # without one it continues the current stream, so set.seed() first also
  # makes it reproducible.
  expect_identical(spline_peak_summary(peaked$fit, seed = 1), p)
  s <- summary(peaked$fit, seed = 1)
  expect_identical(s$spline_peak, p)
  set.seed(5)
  s5 <- summary(peaked$fit)
  set.seed(5)
  expect_identical(summary(peaked$fit)$spline_peak, s5$spline_peak)
  expect_true(s$spline_peak$peak_supported)
  expect_output(print(s), "not a habitat optimum")

  # range = "raster" needs the fitted graph and uses covariate quantiles.
  expect_error(spline_peak_summary(peaked$fit, range = "raster"), "pass it as `data`")
  r <- spline_peak_summary(peaked$fit, range = "raster", data = peaked$graph,
                           probs = c(0.1, 0.9), seed = 1)
  expect_equal(c(r$lower, r$upper),
               unname(stats::quantile(peaked$graph$x$x, c(0.1, 0.9))))
  expect_error(spline_peak_summary(peaked$fit, range = "raster",
                                   data = small_graph_fixture()$graph),
               "not the graph this model was fitted to")
  expect_error(spline_peak_summary(peaked$fit, term = "elevation"), "Unknown smooth term")
})

test_that("spline_peak_summary() keeps the fitted-curve columns when draws are unavailable", {
  peaked <- peak_fixture(-2)
  local_mocked_bindings(.terradish_conductance_vcov = function(fit) {
    p <- length(coef(fit))
    matrix(-1, p, p, dimnames = list(names(coef(fit)), names(coef(fit))))
  })
  expect_message(p <- spline_peak_summary(peaked$fit), "not positive definite")
  expect_true(p$interior_peak)
  expect_true(is.finite(p$peak_location))
  expect_true(is.na(p$peak_draw_fraction))
  expect_true(is.na(p$peak_supported))
  expect_match(attr(p, "status"), "not positive definite")
})

test_that("spline_peak_summary() refuses fits without smooth terms", {
  fx <- small_graph_fixture()
  S <- fx$S
  fit <- terradish(S ~ x + z, fx$graph, measurement_model = wishart_covariance, nu = 100)
  expect_error(spline_peak_summary(fit), "no smooth terms")
  expect_null(summary(fit)$spline_peak)
})
