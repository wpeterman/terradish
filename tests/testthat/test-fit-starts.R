test_that("a fit from one start records that start", {
  fx <- small_graph_fixture()
  S <- fx$S
  fit <- terradish(S ~ x + z, fx$graph, measurement_model = wishart_covariance, nu = 100)
  record <- terradish_starts(fit)
  expect_identical(nrow(record), 1L)
  expect_identical(record$label, "default")
  expect_true(record$selected)
  expect_identical(record$convergence, as.integer(fit$convergence$code))
  expect_identical(record$nuisance_convergence, as.integer(fit$fit$subproblem$convergence))
  expect_identical(record$loglik, as.numeric(fit$loglik))
  expect_output(print(fit), "Starts: 1 \\(1 converged\\)")

  from_theta <- terradish(S ~ x + z, fx$graph, measurement_model = wishart_covariance,
                          nu = 100, theta = c(x = 0.3, z = 0))
  expect_identical(terradish_starts(from_theta)$label, "theta")

  # A record from an older fit is reported as unavailable, not invented.
  old <- fit
  old$starts <- NULL
  expect_error(terradish_starts(old), class = "terradish_unavailable")
})

test_that("starts are all recorded, a failing start is not fatal, and the best converged start is returned", {
  fx <- small_graph_fixture()
  S <- fx$S
  single <- terradish(S ~ x + z, fx$graph, measurement_model = wishart_covariance, nu = 100)
  starts <- list(default = NULL, near = c(x = 0.5, z = -0.1), broken = c(x = 1e6, z = 0))
  fit <- terradish(S ~ x + z, fx$graph, measurement_model = wishart_covariance, nu = 100,
                   starts = starts)
  record <- terradish_starts(fit)
  expect_identical(record$label, names(starts))
  expect_identical(nrow(record), 3L)

  broken <- record[record$label == "broken", ]
  expect_true(nzchar(broken$error))
  expect_true(is.na(broken$loglik))
  expect_false(broken$selected)

  converged <- record$convergence %in% 0L & record$nuisance_convergence %in% 0L
  expect_identical(sum(record$selected), 1L)
  expect_true(record$selected[converged][which.max(record$loglik[converged])])
  expect_identical(as.numeric(fit$loglik), max(record$loglik[converged]))
  expect_match(deparse(fit$call), "starts = starts", fixed = TRUE, all = FALSE)
  expect_output(print(fit), "Starts: 3 \\(2 converged; selected: ")
  expect_output(print(summary(fit)), "Starts: 3")

  # A list holding only the default start reproduces the single fit exactly.
  default_only <- terradish(S ~ x + z, fx$graph, measurement_model = wishart_covariance,
                            nu = 100, starts = list(default = NULL))
  expect_identical(coef(default_only), coef(single))
  expect_identical(logLik(default_only), logLik(single))
  expect_identical(vcov(default_only), vcov(single))
})

test_that("terradish(starts = ) checks its input and reports when every start fails", {
  fx <- small_graph_fixture()
  S <- fx$S
  fit_with <- function(...)
    terradish(S ~ x + z, fx$graph, measurement_model = wishart_covariance, nu = 100, ...)
  expect_error(fit_with(theta = c(x = 0, z = 0), starts = list(default = NULL)),
               "not both")
  expect_error(fit_with(starts = list(a = "x")), "NULL \\(the model default\\) or a numeric")
  expect_error(fit_with(starts = list(a = NULL, a = NULL)), "unique")
  expect_error(fit_with(starts = list(b1 = c(x = 1e6, z = 0), b2 = c(x = -1e6, z = 0))),
               "Every start failed")
  expect_error(terradish(S ~ 1, fx$graph, measurement_model = wishart_covariance, nu = 100,
                         starts = list(default = NULL)),
               "needs conductance terms")
})

test_that("terradish_start_sets() builds default, linear, and scale starts", {
  fx <- small_graph_fixture()
  linear <- terradish_start_sets(~ x + z, fx$graph,
                                 coefficients = c(x = 0.2, z = -0.2))
  expect_identical(names(linear), c("default", "linear_start"))
  expect_null(linear$default)
  # For a log-linear model the projected start is the coefficients themselves.
  expect_equal(linear$linear_start, c(x = 0.2, z = -0.2), tolerance = 1e-10)
  expect_identical(names(terradish_start_sets(~ x + z, fx$graph)), "default")

  spline <- terradish_start_sets(S ~ z + s(x, df = 3), fx$graph,
                                 conductance_model = smooth_loglinear_conductance,
                                 coefficients = c(x = 0.2, z = -0.2))
  expect_identical(names(spline$linear_start), c("z", "s(x).1", "s(x).2", "s(x).3"))
  # The spline start is the least-squares projection of 0.2 x - 0.2 z, so
  # its residual is orthogonal to every model column.
  model <- smooth_loglinear_conductance(~ z + s(x, df = 3), fx$graph$x)
  evaluation <- model(attr(model, "default"))
  X <- evaluation$df__dtheta_matrix / evaluation$conductance
  residual <- 0.2 * fx$graph$x$x - 0.2 * fx$graph$x$z - X %*% spline$linear_start
  expect_lt(max(abs(crossprod(X, residual))), 1e-8)

  expect_error(terradish_start_sets(~ x + z, fx$graph, coefficients = c(q = 1)),
               "not in `data`")
  expect_error(terradish_start_sets(~ 1, fx$graph), "no conductance terms")

  dat <- melip_fixture(1:6)
  surface <- conductance_surface(dat$covariates, dat$coords, directions = 8, saveStack = TRUE)
  cell <- mean(terra::res(dat$covariates))
  gauss <- gaussian_smoothed_loglinear_conductance(surface, scale_vars = c("altitude", "forestcover"),
                                                   sigma_lower = cell, sigma_upper = 6 * cell)
  expect_error(terradish_start_sets(~ altitude + forestcover, surface, gauss),
               "supply `scales`")
  scale_starts <- terradish_start_sets(~ altitude + forestcover, surface, gauss,
    coefficients = c(altitude = 0.2, forestcover = -0.2),
    scales = list(narrow_broad = c(2, 5) * cell, broad_narrow = c(5, 2) * cell))
  expect_identical(names(scale_starts), c("default", "narrow_broad", "broad_narrow"))
  expect_equal(unname(scale_starts$narrow_broad[c("altitude", "forestcover")]), c(0.2, -0.2))
  expect_equal(unname(scale_starts$narrow_broad[c("sigma.altitude", "sigma.forestcover")]),
               c(2, 5) * cell)
  expect_error(terradish_start_sets(~ altitude + forestcover, surface, gauss,
                                    scales = list(c(10, 2) * cell)),
               "outside the model's parameter bounds")
})
