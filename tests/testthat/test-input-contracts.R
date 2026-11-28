# Fast input contracts run on CRAN; slower regressions skip there and run in CI.

test_that("raster graph construction validates CRS, IDs, and available cells", {
  d <- small_graph_fixture()
  wrong_crs <- terra::vect(d$pts, crs = "EPSG:4326")
  expect_error(conductance_surface(d$rasters, terra::wrap(wrong_crs)),
               "different coordinate reference systems")
  expect_error(conductance_surface(d$rasters, d$pts, site_ids = rep("a", nrow(d$pts))),
               "unique, nonempty")
  bad <- terra::setValues(d$rasters[[1L]], NA_real_)
  expect_error(conductance_surface(bad, d$pts), "At least two cells")
  names(d$rasters) <- c("x", "x")
  expect_error(conductance_surface(d$rasters, d$pts), "unique, nonempty")
})

test_that("masked graphs and scaling preserve terra categories with custom ID names", {
  skip_on_cran()  # extended regression; the fast contract checks stay on CRAN
  d <- small_graph_fixture()
  land <- terra::setValues(d$rasters[[1L]], rep(c(10L, 30L, 70L), 12))
  levels(land) <- data.frame(code = c(10L, 30L, 70L), cover = c("Forest", "Marsh", "Open"))
  names(land) <- "cover"
  raw <- c(d$rasters[[1L]], land)
  terra::values(raw)[2L, 1L] <- NA_real_
  # A fresh copy keeps the declared terra categories after value assignment.
  raw[[2L]] <- land
  for (x in list(scale_covariates(raw), scale_to_0_1(raw))) {
    expect_true(terra::is.factor(x[[2L]]))
    expect_equal(terra::values(x[[2L]]), terra::values(land))
    graph <- suppressWarnings(conductance_surface(x, d$pts, directions = 4))
    expect_setequal(levels(graph$x$cover), c("Forest", "Marsh", "Open"))
    expect_false(anyNA(graph$x$cover))
    expect_true(terra::is.factor(graph$stack[[2L]]))
  }
})

test_that("labeled responses and measurement covariates match graph site order", {
  d <- small_graph_fixture()
  ids <- paste0("site", seq_len(nrow(d$pts)))
  graph <- conductance_surface(d$rasters, d$pts, site_ids = ids)
  S <- d$D_gaussian
  dimnames(S) <- list(ids, ids)
  changed <- S[rev(ids), rev(ids)]
  expect_error(terradish(changed ~ x + z, graph), "Response site labels")
  expect_error(terradish_cv_folds(graph, changed ~ x + z, rep(1:3, 4)),
               "Response site labels")
  site <- setNames(seq_along(ids), rev(ids))
  mm <- mlpe_covariates(site)
  expect_error(terradish(S ~ x + z, graph, measurement_model = mm),
               "Measurement covariate site labels")
  expect_no_error(terradish(stats::as.dist(S) ~ 1, graph,
                                 measurement_model = leastsquares))
})

test_that("likelihood validation checks symmetry and the modeled contrast space", {
  d <- small_graph_fixture()
  bad <- d$D_gaussian
  bad[1, 2] <- bad[1, 2] + 1
  expect_error(terradish(bad ~ x + z, d$graph), "symmetric")
  S <- d$S
  v <- c(1, -1, rep(0, nrow(S) - 2L))
  bad_cov <- S - tcrossprod(v)
  expect_error(terradish(bad_cov ~ x + z, d$graph, nu = 100,
    measurement_model = wishart_covariance), "positive semidefinite on site contrasts")
  expect_error(wishart_covariance(d$E, bad_cov, c(1, 0), nu = 100),
               "positive semidefinite on site contrasts")
  # A site mean shift leaves the modeled contrasts unchanged.
  H <- diag(nrow(S)) - 1 / nrow(S)
  expect_no_error(wishart_covariance(d$E, H %*% S %*% H - 2, c(1, 0), nu = 100))
  changed <- .prepare_gw_response(d$D)
  changed[1, 2] <- changed[2, 1] <- 100
  expect_error(generalized_wishart(d$E, changed, c(1, 0), nu = 100), "not squared Euclidean")
})

test_that("formulas keep their defining environment and theta uses parameter names", {
  d <- small_graph_fixture()
  F <- local({ S <- d$D_gaussian; degree <- 2; S ~ I(x^degree) + z })
  fit <- terradish(F, d$graph, measurement_model = leastsquares,
                   control = NewtonRaphsonControl(maxit = 100))
  expect_named(coef(fit), c("I(x^degree)", "z"))
  S <- d$S
  arguments <- list(formula = S ~ x + z, data = d$graph,
                    measurement_model = wishart_covariance, nu = 500)
  first <- do.call(terradish, c(arguments, list(theta = d$theta)))
  second <- do.call(terradish, c(arguments, list(theta = rev(d$theta))))
  expect_equal(logLik(first), logLik(second), tolerance = 1e-12)
  expect_error(do.call(terradish, c(arguments, list(theta = c(wrong = .6, z = -.2)))),
               "names must match")
})

test_that("Gaussian grids and simulations agree at nonunit raster resolution", {
  d <- small_graph_fixture()
  f <- gaussian_smoothed_loglinear_conductance(d$graph, scale_vars = "x",
                                                sigma_lower = 1, sigma_upper = 2)
  theta <- c(x = .6, z = -.2, sigma.x = 1.5)
  model <- f(~x + z, d$graph$x)
  internal <- .conductance_model_to_internal(theta, model)
  E <- terradish_algorithm(model, leastsquares, d$graph, d$D, internal,
    objective = FALSE, gradient = FALSE, hessian = FALSE, partial = FALSE)$covariance
  mat <- function(x) matrix(x, nrow = 1L, dimnames = list(NULL, names(x)))
  S <- d$S
  expect_equal(terradish_distance(mat(theta), ~x + z, d$graph, f,
    covariance = TRUE)$covariance[, , 1L], as.matrix(E))
  expect_equal(terradish_grid(mat(theta), S ~ x + z, d$graph, f,
    wishart_covariance, nu = 100, covariance = TRUE)$covariance[, , 1L],
    as.matrix(E))
  a <- simulate_covariance_response(theta, ~x + z, d$graph, f, sigma = .1, nu = 50, seed = 12)
  b <- simulate_covariance_response(rev(theta), ~x + z, d$graph, f, sigma = .1, nu = 50, seed = 12)
  expect_identical(a$covariance, b$covariance)

  other <- d$graph
  other$x$x <- rev(other$x$x)
  expect_error(terradish(S ~ x + z, other, conductance_model = f,
    measurement_model = wishart_covariance, nu = 100), "original raster graph")
})

test_that("pairwise constructors reject ambiguous names and nonfinite endpoint values", {
  expect_error(pairwise_endpoint_covariates(c(0, 1, Inf)), "finite")
  expect_error(pairwise_endpoint_covariates(rep(1, 5), scale = TRUE), "constant")
  expect_error(mlpe_covariates(matrix(1:6, ncol = 1L,
                         dimnames = list(NULL, "beta"))), "reserved MLPE")
})

test_that("grid evaluation preserves failure status and the caller's random stream", {
  d <- small_graph_fixture()
  theta <- rbind(d$tgrid, c(5000, 0))
  S <- d$D_gaussian
  set.seed(14)
  before <- .Random.seed
  expect_warning(dists <- terradish_distance(theta, ~x + z, d$graph),
                 "distance candidates failed")
  expect_warning(grid <- terradish_grid(theta, S ~ x + z, d$graph,
                                        measurement_model = leastsquares),
                 "grid candidates failed")
  expect_identical(.Random.seed, before)
  expect_identical(dists$status$status, c("OK", "ERROR"))
  expect_true(all(is.na(dists$distance[, , 2L])))
  expect_match(grid$status$reason[2L], "non-finite")
  expect_true(is.finite(grid$loglik[1L]))
  expect_equal(terradish_distance(matrix(0), ~1, d$graph)$distance,
               terradish_distance(matrix(0, nrow = 1L, ncol = 2L), ~x + z, d$graph)$distance)
})

test_that("row numbers and repeated labels leave sites positional", {
  skip_on_cran()  # extended regression; the fast contract checks stay on CRAN
  d <- small_graph_fixture()
  n <- nrow(d$pts)
  pops <- paste0("pop", seq_len(n))
  # Dropping a row leaves integer row names that are row numbers, not IDs.
  sites <- data.frame(pop = c(pops, "unsampled"), x = c(d$pts[, 1], 1),
                      y = c(d$pts[, 2], 1), env = c(sin(seq_len(n)), 0))
  sites <- sites[sites$pop != "unsampled", ]
  graph <- conductance_surface(d$rasters, sites[c("x", "y")], directions = 4)
  expect_null(graph$site_ids)
  S <- d$D_gaussian
  dimnames(S) <- list(pops, pops)
  expect_s3_class(terradish(S ~ x + z, graph, measurement_model = leastsquares),
                  "terradish")
  labeled <- conductance_surface(d$rasters, sites[c("x", "y")], directions = 4,
                                  site_ids = pops)
  expect_s3_class(terradish(S ~ x + z, labeled,
                            measurement_model = mlpe_covariates(sites["env"])),
                  "terradish")
  rownames(sites) <- pops
  expect_identical(conductance_surface(d$rasters, sites[c("x", "y")],
                                       directions = 4)$site_ids, pops)
  # Individuals labeled by population repeat labels and are matched by position.
  repeated <- d$D_gaussian
  dimnames(repeated) <- rep(list(rep(c("a", "b", "c"), length.out = n)), 2)
  expect_s3_class(terradish(repeated ~ x + z, labeled, measurement_model = leastsquares),
                  "terradish")
})

test_that("the response is read in user frames and design variables are layers", {
  skip_on_cran()  # extended regression; the fast contract checks stay on CRAN
  d <- small_graph_fixture()
  graph <- d$graph
  # A response that exists only in the caller is not replaced by stats::D.
  formula <- D ~ x + z
  environment(formula) <- globalenv()
  fit_in <- function(D) terradish(formula, graph, measurement_model = leastsquares)
  expect_s3_class(fit_in(d$D_gaussian), "terradish")
  # Different responses in the formula and a user's calling frame are
  # ambiguous. The helper lives under the global environment, as user code does.
  local_formula <- local({ gd <- d$D_gaussian; gd ~ x + z })
  helper <- function(f, gd) terradish(f, graph, measurement_model = leastsquares)
  environment(helper) <- list2env(list(graph = graph), parent = globalenv())
  expect_error(helper(local_formula, 2 * d$D_gaussian), "different values")
  # A vector with one value per cell is not a raster layer of the graph.
  forest <- seq_len(nrow(graph$x))
  S <- d$D_gaussian
  expect_error(terradish(S ~ x + forest, graph, measurement_model = leastsquares),
               "`forest` is not a raster layer")
  expect_error(terradish(S ~ x + absent, graph, measurement_model = leastsquares),
               "`absent` is not a raster layer")
})

test_that("inputs name constant covariates, unchecked CRS, and stale rasters", {
  skip_on_cran()  # extended regression; the fast contract checks stay on CRAN
  d <- small_graph_fixture()
  site <- data.frame(env = rep(2, 12), other = sin(1:12))
  expect_error(pairwise_endpoint_covariates(site, scale = FALSE), "constant: env")
  expect_error(pairwise_covariates(flat = dist(rep(1, 12)) + 1), "constant: flat")
  # Fold and landmark subsets can make a covariate constant; they still build.
  varied <- data.frame(env = c(rep(0, 6), 1, 1, 0, 1, 1, 0), wet = sin(1:12))
  model <- mlpe_covariates(pairwise_endpoint_covariates(varied))
  expect_s3_class(attr(model, "subsetter")(1:6), "terradish_measurement_model")
  expect_warning(conductance_surface(d$rasters, terra::vect(d$pts), directions = 4),
                 "no coordinate reference system")
  # Serializing drops the raster's pointer, as saveRDS() does across sessions.
  stale <- d$graph
  stale$stack <- unserialize(serialize(d$graph$stack, NULL))
  expect_error(gaussian_smoothed_loglinear_conductance(stale, scale_vars = "x"),
               "saveRDS")
  expect_named(wishart_covariance(d$E, Matrix::Matrix(d$S))$phi, c("tau", "sigma"))
  expect_named(generalized_wishart(d$E, stats::as.dist(d$D))$phi, c("tau", "sigma"))
})
