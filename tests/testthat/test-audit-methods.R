# These cover combinations that the compact archive example set cannot exercise.
skip_on_cran()

test_that("fitted-result method status survives slimming and missing curvature", {
  d <- method_audit_fixture()
  S <- d$S
  fit <- terradish(S ~ x + z, d$graph, measurement_model = wishart_covariance,
                   theta = d$theta, nu = 500)
  bad <- fit
  bad$mle$hessian[,] <- 0
  expect_match(attr(vcov(bad), "status")$reason, "observed information")
  expect_true(all(is.na(confint(bad))))
  expect_true(all(is.na(summary(bad)$ztable[, "Std. Error"])))
  expect_s3_class(plot(bad, type = "surface", data = d$graph), "ggplot")

  thin <- slim_terradish(fit, drop = c("response", "submodels"))
  expect_equal(fitted(thin), fitted(fit))
  expect_error(residuals(thin), class = "terradish_unavailable")
  expect_error(plot(thin, type = "fit"), class = "terradish_unavailable")
  expect_equal(nrow(AIC(fit, thin)), 2L)
  wrong <- fit
  wrong$comparison$observations_id <- "changed"
  expect_error(aic_table(list(thin, wrong)), "same response matrix")
  wrong <- fit
  wrong$comparison$graph_domain <- "changed"
  expect_error(BIC(fit, wrong), "common graph domain")
  expect_error(anova(fit, fit, fit), "exactly two")
  class(fit) <- "radish"
  expect_equal(nobs(fit), nrow(S))
  expect_equal(dim(vcov(fit)), c(2L, 2L))
})

test_that("surface plots handle fractional levels and raster-free uniform graphs", {
  d <- method_audit_fixture()
  S <- d$S
  graph <- conductance_surface(d$rasters, d$pts, directions = 4, saveStack = FALSE)
  fit <- terradish(S ~ x + z, graph, measurement_model = wishart_covariance,
                   theta = d$theta, nu = 500)
  expect_named(as.data.frame(conductance(graph, fit, quantile = .925)),
               c("est", "lower92.5", "upper92.5"))
  p <- plot(fit, type = "surface", data = graph, quantile = .925)
  expect_length(p, 3L)
  expect_silent(ggplot2::ggplot_build(p[[1L]]))
  expect_error(conductance(graph, fit, quantile = 1.1), "strictly between")
  expect_error(plot(fit, type = "marginal", data = graph, n = 0), "at least two")

  uniform <- terradish(S ~ 1, graph, measurement_model = wishart_covariance, nu = 500)
  surface <- conductance(graph, uniform)
  expect_true(all(surface[, "est"] == 1))
  expect_true(all(is.na(surface[, c("lower95", "upper95")])))
  expect_match(attr(surface, "status")$reason, "uniform")
})

test_that("response plots follow the measurement-scale means and environmental kernels", {
  d <- method_audit_fixture()
  g <- d$graph
  site <- data.frame(env = sin(seq_len(nrow(d$S))))
  km <- wishart_covariates(site, transform = "sqdiff")
  K <- attr(km, "kernel_covariates")[, , 1L]
  S <- d$S + .04 * K
  fit <- terradish(S ~ x + z, g, theta = d$theta, nu = 500, measurement_model = km)
  expected <- .center_response(fitted(fit))
  p <- plot(fit, type = "fit")
  expect_equal(p$data$fitted, expected[lower.tri(expected, diag = TRUE)])
  p <- plot(fit, type = "marginal_response", data = g, marginal_covariates = "x",
            n = 3L, covariance_view = "full")
  phi <- fit$fit$phi[, 1L]
  for (i in seq_len(nrow(p$data))) {
    x <- g$x
    x$x <- p$data$x[i]
    model <- .loglinear_prediction_model(fit$submodels$f_internal, x)
    E <- terradish_algorithm(model, leastsquares, g, S, coef(fit),
      objective = FALSE, gradient = FALSE, hessian = FALSE, partial = FALSE)$covariance
    value <- km(as.matrix(E), S, phi = phi, nu = 500, gradient = FALSE,
                hessian = FALSE, partial = FALSE)$fitted
    expect_equal(p$data$est[i], mean(value[lower.tri(value, diag = TRUE)]))
  }

  D <- dist_from_cov(S)
  gw <- wishart_covariates(site, transform = "sqdiff", model = "generalized_wishart")
  fit_gw <- terradish(D ~ x + z, g, theta = d$theta, nu = 500, measurement_model = gw)
  p_gw <- plot(fit_gw, type = "marginal_response", data = g, marginal_covariates = "x", n = 3L)
  expect_match(p_gw$labels$y, "squared genetic distance")
  expect_true(all(is.finite(p_gw$data$est)))
})

test_that("marginal plots retain learned transforms and include nominal levels", {
  d <- method_audit_fixture()
  S <- d$S
  fit <- terradish(S ~ scale(x) + z, d$graph, measurement_model = wishart_covariance, nu = 500)
  p <- plot(fit, type = "marginal", data = d$graph, n = 3L, marginal_covariates = "x")
  b <- coef(fit)
  expected <- exp(b[["scale(x)"]] * (p$data$x - mean(d$graph$x$x)) / sd(d$graph$x$x) +
                    b[["z"]] * mean(d$graph$x$z))
  expect_equal(p$data$est, expected)

  land <- terra::setValues(d$rasters[[1L]], rep(c(10, 20, 30), 12L))
  levels(land) <- data.frame(code = c(10, 20, 30), label = c("A", "B", "C"))
  names(land) <- "cover"
  g <- suppressWarnings(conductance_surface(land, d$pts, directions = 4))
  E <- terradish_distance(matrix(c(.35, -.2), 1), ~cover, g, covariance = TRUE)$covariance[, , 1L]
  S <- .8 * E + .1 * diag(nrow(E))
  fit <- terradish(S ~ cover, g, measurement_model = wishart_covariance, nu = 500)
  p <- plot(fit, type = "marginal_response", data = g, n = 3L)
  expect_setequal(as.character(p$data$x), c("A", "B", "C"))
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("Gaussian predictions and profiles survive saveRDS with retained settings", {
  d <- method_audit_fixture()
  g <- d$graph
  factory <- gaussian_smoothed_loglinear_conductance(g, scale_vars = "x",
                                                    sigma_lower = 1, sigma_upper = 2)
  theta <- c(x = .7, z = -.3, sigma.x = 1.55)
  te <- matrix(theta, 1L, dimnames = list(NULL, names(theta)))
  E <- terradish_distance(te, ~x + z, g, factory, covariance = TRUE)$covariance[, , 1L]
  S <- .8 * E + .11 * diag(nrow(E))
  fit <- terradish(S ~ x + z, g, factory, wishart_covariance, nu = 600, theta = theta)
  path <- tempfile(fileext = ".rds")
  saveRDS(fit, path)
  saved <- readRDS(path)
  expect_equal(terra::values(conductance(g, saved)), terra::values(conductance(g, fit)))
  expect_s3_class(plot(slim_terradish(saved), type = "sigma", n = 10L), "ggplot")
  expect_s3_class(plot(saved, type = "marginal_response", data = g,
                       marginal_covariates = "x", n = 3L), "ggplot")
  refit <- terradish
  upper_attempts <- 0L
  local_mocked_bindings(terradish = function(theta, ...) {
    candidate <- refit(theta = theta, ...)
    if (abs(theta[["sigma.x"]] - 2) < 1e-12) {
      upper_attempts <<- upper_attempts + 1L
      if (upper_attempts == 1L) candidate$convergence$code <- 2L
    }
    candidate
  }, .package = "terradish")
  profile <- gaussian_scale_profile(saved, "x", n = 5)
  expect_equal(profile$grid$refits[profile$grid$sigma == 2], 2L)
  expect_lte(profile$interval[1L], coef(saved)[["sigma.x"]])
  expect_gte(profile$interval[2L], coef(saved)[["sigma.x"]])
})

test_that("CV checkpoints bind fitting controls and can retry a failed row", {
  d <- method_audit_fixture()
  S <- d$S
  path <- tempfile(fileext = ".rds")
  args <- list(data = d$graph, formulas = S ~ 1, folds = rep(1:3, 4),
               model = wishart_covariance, nu = 150, baseline = FALSE,
               checkpoint = path, control = NewtonRaphsonControl(maxit = 60))
  first <- do.call(terradish_cv_folds, args)
  expect_equal(first$summary$n_folds_ok, 3L)
  changed <- args
  changed$control <- NewtonRaphsonControl(maxit = 100)
  expect_error(do.call(terradish_cv_folds, changed), "not compatible")
  saved <- readRDS(path)
  saved$results$error[1L] <- "previous interruption"
  saved$results$loglik[1L] <- NA_real_
  saveRDS(saved, path)
  second <- do.call(terradish_cv_folds, c(args, list(retry_failed = TRUE)))
  expect_equal(second$summary$total_loglik, first$summary$total_loglik)
})

test_that("Wishart simulation distinguishes invalid permutations and valid draws", {
  d <- method_audit_fixture()
  unit <- eigen(d$E, symmetric = TRUE)$vectors[, 1L]
  S <- tcrossprod(unit)
  fit <- suppressWarnings(terradish(S ~ 1, d$graph,
    measurement_model = wishart_covariance, nu = 500))
  expect_warning(permuted <- simulate(fit, nsim = 10, seed = 213),
                 "outside the likelihood support")
  expect_true(any(!attr(permuted, "admissibility")$admissible))
  draws <- simulate(fit, nsim = 2, seed = 2, method = "parametric")
  expect_gte(min(eigen(draws[, , 1L], symmetric = TRUE, only.values = TRUE)$values), -1e-9)
  expect_error(simulate_covariance_response(d$theta, ~x + z, d$graph,
     nu = 40, tau = 0, sigma = 0), "positive variance")
})

test_that("scale search returns ineligible candidate reasons and keeps geometry fixed", {
  d <- method_audit_fixture()
  S <- d$S
  opt <- terradish_scale_optim(S ~ x + z, d$rasters, d$pts, search = "grid",
    scale_grid = list(x = c(-1, 2), z = 2), directions = 4,
    measurement_model = wishart_covariance, nu = 500,
    control = NewtonRaphsonControl(maxit = 1))
  expect_true(any(grepl("^ERROR", opt$evaluations$status)))
  expect_true(any(grepl("^NONCONVERGED", opt$evaluations$status)))
  expect_identical(opt$convergence, 2L)
  expect_null(opt$fit)
})

test_that("landmark warm starts keep environmental covariates and sites aligned", {
  d <- method_audit_fixture()
  sites <- data.frame(env = sin(seq_len(nrow(d$S))))
  mm <- wishart_covariates(sites, transform = "sqdiff")
  S <- d$S + .04 * attr(mm, "kernel_covariates")[, , 1L]
  fit <- terradish(S ~ x + z, d$graph, measurement_model = mm, nu = 500,
    theta = d$theta, approximation = "landmark",
    approximation_control = list(n_landmarks = 8L))
  expect_true(fit$approximation$used)
  expect_equal(fit$approximation$full_focal, nrow(S))
  expect_equal(fit$fit$subproblem$convergence, 0)
  expect_true(is.finite(fit$loglik))
})

test_that("uniform covariance power candidates are eligible without invented recovery", {
  d <- method_audit_fixture()
  design <- covariance_response_power(d$theta, ~x + z, d$graph,
    sample_sizes = nrow(d$S), strategies = "sequential", nsim = 1,
    fit_models = list(uniform = ~1, fitted = ~x + z), sigma = .1,
    nu = 400, seed = 31, control = NewtonRaphsonControl(maxit = 100))
  uniform <- design$results[design$results$model == "uniform", ]
  expect_true(uniform$likelihood_eligible)
  expect_false(uniform$surface_recovery_available)
  expect_true(is.na(uniform$conductance_recovered))
})

test_that("Wald uncertainty scales with parameter units", {
  d <- method_audit_fixture()
  D <- d$D_gaussian
  wide <- d$rasters[["z"]] * 1e4
  names(wide) <- "wide"
  graph <- conductance_surface(c(d$rasters[["x"]], wide), d$pts, directions = 4)
  unit <- terradish(D ~ x + z, d$graph, measurement_model = mlpe)
  scaled <- terradish(D ~ x + wide, graph, measurement_model = mlpe)
  expect_null(attr(vcov(scaled), "status"))
  expect_equal(unname(sqrt(diag(vcov(scaled))) * c(1, 1e4)),
               unname(sqrt(diag(vcov(unit)))), tolerance = 1e-4)
})

test_that("environmental ratios follow the shared information policy", {
  d <- method_audit_fixture()
  D <- d$D_gaussian
  # Identical columns leave the environmental coefficients unidentified.
  site <- data.frame(env = sin(1:12), env_copy = sin(1:12))
  mm <- mlpe_covariates(pairwise_endpoint_covariates(site, transform = "sqdiff"))
  fit <- terradish(D ~ x + z, d$graph, measurement_model = mm)
  ratio <- terradish_ibe_ratio(fit)
  expect_true(all(is.finite(ratio$ratio)))
  expect_true(all(is.na(ratio$SE) & is.na(ratio$lower) & is.na(ratio$upper)))
  expect_identical(attr(ratio, "status")$code, "unusable_information")
  expect_output(print(summary(fit)), "Ratio uncertainty")
  uniform <- terradish(D ~ 1, d$graph, measurement_model = mm)
  expect_no_error(summary(uniform))
  identified <- terradish(D ~ x + z, d$graph,
                          measurement_model = mlpe_covariates(site["env"]))
  expect_null(attr(terradish_ibe_ratio(identified), "status"))
  stalled <- identified
  stalled$convergence$code <- 1L
  expect_identical(attr(terradish_ibe_ratio(stalled), "status")$code, "nonconverged_fit")
})

test_that("the fitting factory reuses the fitted design in marginal plots", {
  d <- method_audit_fixture()
  panel <- function(p) if (inherits(p, "ggplot")) p else p[[1L]]
  S <- d$S
  fit <- terradish(S ~ scale(x) + z, d$graph, measurement_model = wishart_covariance,
                   nu = 500)
  default <- plot(fit, type = "marginal", data = d$graph, n = 4,
                  marginal_covariates = "x")
  supplied <- plot(fit, type = "marginal", data = d$graph, n = 4,
                   marginal_covariates = "x", conductance_model = loglinear_conductance)
  expect_equal(panel(supplied)$data$est, panel(default)$data$est)
})

test_that("response bands hold boundary nuisance parameters fixed", {
  d <- method_audit_fixture()
  S0 <- .8 * d$E
  fit <- terradish(S0 ~ x + z, d$graph, measurement_model = wishart_covariance,
                   theta = d$theta, nu = 500)
  expect_true(isTRUE(fit$fit$residual_variance_zero_limit))
  p <- plot(fit, type = "marginal_response", data = d$graph, n = 3)
  bands <- if (inherits(p, "ggplot")) p$data else p[[1L]]$data
  expect_true(all(is.finite(bands$lower) & is.finite(bands$upper)))
})

test_that("residual permutation works for custom measurement models", {
  d <- method_audit_fixture()
  custom <- function(E, S, phi, nu = NULL, gradient = TRUE, hessian = TRUE,
                     partial = TRUE, nonnegative = TRUE, validate = FALSE)
    mlpe(E, S, phi, nu = nu, gradient = gradient, hessian = hessian,
         partial = partial, nonnegative = nonnegative, validate = validate)
  attributes(custom) <- attributes(mlpe)
  D <- d$D_gaussian
  fit <- terradish(D ~ x + z, d$graph, measurement_model = custom)
  sims <- simulate(fit, nsim = 2, seed = 1)
  expect_equal(dim(sims), c(12L, 12L, 2L))
  expect_true(all(is.na(attr(sims, "admissibility")$admissible)))
  expect_error(simulate(fit, method = "parametric"), "known measurement family")
})
