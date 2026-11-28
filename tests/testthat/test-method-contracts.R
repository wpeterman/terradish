# These cover combinations that the compact archive example set cannot exercise.
skip_on_cran()

test_that("fitted-result method status survives slimming and missing curvature", {
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
  S <- d$S
  path <- tempfile(fileext = ".rds")
  args <- list(data = d$graph, formulas = S ~ 1, folds = rep(1:3, 4),
               model = wishart_covariance, nu = 150, baseline = FALSE,
               checkpoint = path, control = NewtonRaphsonControl(maxit = 60))
  first <- do.call(terradish_cv_folds, args)
  expect_equal(first$summary$n_folds_ok, 3L)
  changed <- args
  changed$control <- NewtonRaphsonControl(maxit = 100)
  expect_error(do.call(terradish_cv_folds, changed), "Changed: fit arguments")
  # The worker count changes only speed, so a finished run resumes on any count.
  more_cores <- do.call(terradish_cv_folds, utils::modifyList(args, list(cores = 2L)))
  expect_equal(more_cores$summary$total_loglik, first$summary$total_loglik)
  writeLines("not a checkpoint", path)
  expect_error(do.call(terradish_cv_folds, args), "Could not read the checkpoint")
  # Rewrite a valid checkpoint before testing retries.
  do.call(terradish_cv_folds, utils::modifyList(args, list(resume = FALSE)))
  saved <- readRDS(path)
  saved$results$error[1L] <- "previous interruption"
  saved$results$loglik[1L] <- NA_real_
  saveRDS(saved, path)
  second <- do.call(terradish_cv_folds, c(args, list(retry_failed = TRUE)))
  expect_equal(second$summary$total_loglik, first$summary$total_loglik)
})

test_that("Wishart simulation distinguishes invalid permutations and valid draws", {
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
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
  d <- small_graph_fixture()
  S0 <- .8 * d$E
  fit <- terradish(S0 ~ x + z, d$graph, measurement_model = wishart_covariance,
                   theta = d$theta, nu = 500)
  expect_true(isTRUE(fit$fit$residual_variance_zero_limit))
  p <- plot(fit, type = "marginal_response", data = d$graph, n = 3)
  bands <- if (inherits(p, "ggplot")) p$data else p[[1L]]$data
  expect_true(all(is.finite(bands$lower) & is.finite(bands$upper)))
})

test_that("residual permutation works for custom measurement models", {
  d <- small_graph_fixture()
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

test_that("single-fit criteria flag unconverged fits and printing names gaps", {
  d <- small_graph_fixture()
  D <- d$D_gaussian
  fit <- terradish(D ~ x + z, d$graph, measurement_model = mlpe)
  expect_null(names(AIC(fit)))
  expect_null(names(BIC(fit)))
  stalled <- fit
  stalled$convergence$code <- 1L
  expect_warning(AIC(stalled), "did not converge")
  expect_warning(BIC(stalled), "did not converge")
  expect_identical(attr(logLik(stalled), "status")$code, "nonconverged_fit")
  legacy <- fit
  legacy$fit$subproblem$convergence <- NULL
  expect_output(print(legacy), "measurement optimization code: not recorded")
  # Each block's reason is labeled, so identical reasons stay distinguishable.
  s <- summary(fit)
  s$inference$conductance <- list(code = "test", reason = "conductance reason")
  expect_output(print(s), "Conductance uncertainty: conductance reason")
})

test_that("comparisons accept graph labels and keep slim-fit reasons", {
  d <- small_graph_fixture()
  D <- d$D_gaussian
  ids <- paste0("s", 1:12)
  dimnames(D) <- list(ids, ids)
  labeled <- conductance_surface(d$rasters, d$pts, directions = 4, site_ids = ids)
  full <- terradish(D ~ x + z, labeled, measurement_model = mlpe)
  # The unlabeled graph takes the same labels from the response.
  small <- suppressWarnings(terradish(D ~ x, d$graph, measurement_model = mlpe))
  expect_equal(nrow(aic_table(list(full, small), mod_names = c("full", "small"))), 2L)
  expect_error(anova(slim_terradish(full), small), class = "terradish_unavailable")
  expect_match(slim_terradish(full)$leverage$status$predictor, "slim_terradish")
})

test_that("marginal response needs the fitted graph and ratios survive missing covariance", {
  d <- small_graph_fixture()
  D <- d$D_gaussian
  fit <- terradish(D ~ x + z, d$graph, measurement_model = mlpe)
  shifted <- d$rasters
  shifted[["x"]] <- shifted[["x"]] * 2
  other <- conductance_surface(shifted, d$pts, directions = 4)
  expect_error(plot(fit, type = "marginal_response", data = other, n = 3),
               class = "terradish_unavailable")
  site <- data.frame(env = sin(1:12) + seq_len(12) / 10)
  model <- mlpe_covariates(pairwise_endpoint_covariates(site, transform = "sqdiff"))
  # Convergence does not matter here; only the stored covariance is removed.
  joint <- suppressWarnings(terradish(D ~ x + z, d$graph, measurement_model = model))
  joint$fit$phi_vcov_joint <- NULL
  ratio <- terradish_ibe_ratio(joint)
  expect_true(all(is.finite(ratio$ratio)))
  expect_identical(attr(ratio, "status")$code, "missing_information")
})

test_that("plots label intervals and type unsupported requests", {
  d <- small_graph_fixture()
  g <- d$graph
  D <- d$D_gaussian
  fit <- terradish(D ~ x + z, g, measurement_model = mlpe)
  expect_error(plot(fit, type = "sigma"), class = "terradish_unavailable")
  response <- plot(fit, type = "marginal_response", data = g, n = 3,
                   marginal_covariates = "x")
  expect_identical(response$labels$y, "Mean fitted genetic distance")
  factory <- gaussian_smoothed_loglinear_conductance(g, scale_vars = "x",
                                                    sigma_lower = 1, sigma_upper = 2)
  theta <- c(x = .7, z = -.3, sigma.x = 1.55)
  te <- matrix(theta, 1L, dimnames = list(NULL, names(theta)))
  E <- terradish_distance(te, ~x + z, g, factory, covariance = TRUE)$covariance[, , 1L]
  S <- .8 * E + .11 * diag(nrow(E))
  gauss <- terradish(S ~ x + z, g, factory, wishart_covariance, nu = 600, theta = theta)
  labels <- function(p) unlist(lapply(ggplot2::ggplot_build(p)$data, function(z) z$label))
  expect_true(any(grepl("92.5% Wald CI",
                        labels(plot(gauss, type = "sigma", n = 10, quantile = .925)))))
  panels <- plot(gauss, type = "marginal", data = g, n = 5)
  expect_identical(unname(vapply(panels, function(p) p$labels$title, "")),
                   c("x (smoothed scale)", "z"))
  expect_warning(plot(gauss, type = "marginal", data = g, n = 5, covariates = d$rasters),
                 "ignored")
  shifted <- d$rasters
  shifted[["x"]] <- shifted[["x"]] * 2
  other <- conductance_surface(shifted, d$pts, directions = 4)
  expect_error(plot(gauss, type = "marginal", data = other, n = 5),
               class = "terradish_unavailable")
})

test_that("focal limits skip factor layers and reference levels draw no bar", {
  d <- small_graph_fixture()
  D <- d$D_gaussian
  land <- terra::as.factor(terra::setValues(d$rasters[["x"]], rep(c(1, 2, 3), 12)))
  levels(land) <- data.frame(ID = 1:3, cover = c("A", "B", "C"))
  names(land) <- "land"
  g <- suppressWarnings(conductance_surface(c(d$rasters[["x"]], land), d$pts,
                                            directions = 4))
  fit <- terradish(D ~ x + land, g, measurement_model = mlpe)
  expect_warning(plot(fit, type = "surface", data = g, support = "focal"), NA)
  single <- suppressWarnings(terradish(D ~ land, g, measurement_model = mlpe))
  p <- plot(single, type = "marginal", data = g)
  built <- ggplot2::ggplot_build(if (inherits(p, "ggplot")) p else p[[1L]])
  expect_equal(nrow(built$data[[2L]]), 2L)
  custom <- function(formula, x) loglinear_conductance(formula, x)
  attributes(custom) <- attributes(loglinear_conductance)
  own <- terradish(D ~ x + z, d$graph, conductance_model = custom,
                   measurement_model = mlpe)
  expect_error(conductance(d$graph, own, support = "focal"), "support = 'none'",
               class = "terradish_unavailable")
  nostack <- conductance_surface(d$rasters, d$pts, directions = 4, saveStack = FALSE)
  plain <- terradish(D ~ x + z, nostack, measurement_model = mlpe)
  expect_warning(plot(plain, type = "marginal", data = nostack, n = 5,
                      covariates = d$rasters), "saved raster stack")
})

test_that("grids read named candidates and flag unusable ones", {
  d <- small_graph_fixture()
  S <- d$S
  ids <- paste0("s", 1:12)
  labeled <- conductance_surface(d$rasters, d$pts, directions = 4, site_ids = ids)
  grid <- terradish_grid(theta = c(x = .6, z = -.2), formula = S ~ x + z, data = labeled,
                         measurement_model = wishart_covariance, nu = 150,
                         covariance = TRUE)
  expect_identical(grid$status$status, "OK")
  expect_identical(dimnames(grid$covariance)[[1L]], ids)
  extreme <- suppressWarnings(terradish_distance(rbind(c(0, 0), c(800, 0)), ~ x + z,
                                                 d$graph))
  expect_identical(extreme$status$status, c("OK", "ERROR"))
  expect_true(all(is.na(extreme$distance[, , 2L])))
  expect_error(terradish_distance(c(.1, .2), ~ x + z, d$graph), "named vector")
  folds <- setNames(rep(1:3, 4), rev(ids))
  expect_error(terradish_cv_folds(labeled, S ~ 1, folds, model = wishart_covariance,
                                  nu = 150, baseline = FALSE), "Fold site labels")
})

test_that("scale searches validate scales and select only converged fits", {
  d <- small_graph_fixture()
  S <- d$S
  expect_error(terradish_scale_optim(S ~ x + z, d$rasters, d$pts,
                                     lower = c(x = 0, z = 1), upper = c(x = 2, z = 3),
                                     search = "coordinate",
                                     measurement_model = wishart_covariance, nu = 150),
               "positive distances")
  none <- suppressWarnings(terradish_scale_optim(
    S ~ x + z, d$rasters, d$pts, lower = c(x = 1, z = 1), upper = c(x = 2, z = 2),
    search = "grid", grid_points = 2, measurement_model = wishart_covariance, nu = 150,
    control = NewtonRaphsonControl(maxit = 1)))
  expect_identical(none$convergence, 2L)
  expect_null(none$fit)
  expect_null(none$surface)
})

test_that("power selection records incomplete comparisons and uniform truth has no recovery", {
  rows <- data.frame(AIC = c(1, NA), AICc = c(1, 2), Delta_AIC = NA_real_,
                     Delta_AICc = NA_real_, selected_AIC = FALSE, selected_AICc = FALSE)
  marked <- .covariance_power_mark_selection(rows)
  # The eligible candidate still wins, but the comparison is marked incomplete.
  expect_identical(marked$selected_AIC, c(TRUE, FALSE))
  expect_false(any(marked$selection_complete))
  expect_identical(marked$selected_AICc, c(TRUE, FALSE))
  # A uniform generating surface has no pattern to recover, even for a failed fit.
  row <- .covariance_power_result_row("s", "random", 12L, 1L, 1L, "forest", "ERROR: test",
                                      0, 12L, 66, NULL, rep(1, 36), .5)
  expect_true(is.na(row$conductance_recovered))
  expect_false(row$surface_recovery_available)
})
