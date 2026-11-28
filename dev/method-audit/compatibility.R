# Cross seven conductance designs with seven measurement specifications.
# Run with Rscript --vanilla dev/method-audit/compatibility.R <library> <results.tsv>,
# or source after pkgload::load_all() and call run_matrix() for development.
args <- commandArgs(trailingOnly = TRUE)
if (sys.nframe() == 0L && length(args) >= 1L && nzchar(args[1L]))
  .libPaths(c(args[1L], .libPaths()))
suppressPackageStartupMessages({
  library(terradish)
  library(terra)
})
internal <- function(name) getFromNamespace(name, "terradish")
report <- new.env(parent = emptyenv())
report$rows <- list()
report$context <- "setup"
add <- function(method, status, detail = "", notes = "") {
  row <- data.frame(context = report$context, method, status, detail, notes)
  report$rows[[length(report$rows) + 1L]] <- row
  invisible(NULL)
}
observe <- function(method, action, summarize = function(x) paste(class(x), collapse = "/")) {
  conditions <- new.env(parent = emptyenv())
  conditions$text <- character()
  result <- tryCatch(withCallingHandlers({
    value <- force(action)
    list(ok = TRUE, value = value, detail = summarize(value))
  }, warning = function(w) {
    conditions$text <- c(conditions$text, paste("warning", conditionMessage(w)))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    conditions$text <- c(conditions$text, paste("message", trimws(conditionMessage(m))))
    invokeRestart("muffleMessage")
  }), error = function(e) list(ok = FALSE, detail = conditionMessage(e)))
  add(method, if (result$ok) "returned" else "error", result$detail,
      paste(unique(conditions$text), collapse = " | "))
  if (isTRUE(result$ok)) result$value else NULL
}
checkpoint <- function(path) {
  utils::write.table(do.call(rbind, report$rows), path, sep = "\t",
                     row.names = FALSE, quote = TRUE, qmethod = "double",
                     fileEncoding = "UTF-8")
}
number <- function(x) paste(format(signif(x, 8), trim = TRUE), collapse = ", ")
inspect_numeric <- function(x) {
  v <- if (inherits(x, "SpatRaster")) as.numeric(values(x)) else as.numeric(x)
  paste0(paste(class(x), collapse = "/"), " ",
         paste(dim(x), collapse = "x"), ", finite ", sum(is.finite(v)), "/", length(v),
         if (any(is.finite(v))) paste0(", range ", number(range(v[is.finite(v)]))) else "")
}
inspect_plot <- function(x) {
  plots <- if (inherits(x, "ggplot")) list(x) else x
  stopifnot(length(plots) > 0L, all(vapply(plots, inherits, logical(1), "ggplot")))
  grDevices::pdf(file = NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (panel in plots) print(panel)
  paste(length(plots), "panels,",
        paste(vapply(plots, function(p) nrow(p$data), integer(1)), collapse = ","),
        "rows")
}
projected <- "EPSG:32617"
r <- rast(nrows = 8, ncols = 8, xmin = 0, xmax = 16, ymin = 0, ymax = 16, crs = projected)
cells <- c(1, 8, 12, 19, 24, 30, 37, 43, 50, 54, 57, 64)
pts <- xyFromCell(r, cells)
x <- setValues(r, sin(seq_len(ncell(r)) / 5) + seq_len(ncell(r)) / 55)
z <- setValues(r, cos(seq_len(ncell(r)) / 7) + (seq_len(ncell(r)) %% 8) / 7)
names(x) <- "x"
names(z) <- "z"
cover <- setValues(r, c(10, 30, 70)[(seq_len(ncell(r)) * 17 %/% 11) %% 3 + 1])
levels(cover) <- data.frame(ID = c(10, 30, 70), VALUE = c("Forest", "Marsh", "Open"))
names(cover) <- "cover"
mixed <- c(x, cover, z)
numeric_stack <- c(x, z)
g <- conductance_surface(numeric_stack, pts, directions = 4)
g_cat <- suppressWarnings(conductance_surface(cover, pts, directions = 4))
g_mix <- suppressWarnings(conductance_surface(mixed, pts, directions = 4))
masked <- numeric_stack
values(masked)[c(4, 6), 2] <- NA_real_
g_mask <- suppressWarnings(conductance_surface(masked, pts, directions = 4))
g_gauss <- gaussian_smoothed_loglinear_conductance(g, scale_vars = "x",
                                                  sigma_lower = 1, sigma_upper = 4)
env <- data.frame(env = cos(seq_along(cells) * 2) + seq_along(cells) / 5)
pw <- pairwise_endpoint_covariates(env, transform = "sqdiff")
cw <- wishart_covariates(pairwise_covariates(pw), model = "wishart_covariance")
gw <- wishart_covariates(pairwise_covariates(pw), model = "generalized_wishart")
mc <- mlpe_covariates(pw)
K <- attr(cw, "kernel_covariates")[, , 1]
families <- list(LS = leastsquares, MLPE = mlpe, MLPE_IBE = mc,
                 CovWishart = wishart_covariance, CovWishart_IBE = cw,
                 GenWishart = generalized_wishart, GenWishart_IBE = gw)
configurations <- list(
  linear_numeric = list(graph = g, formula = ~x + z, factory = loglinear_conductance),
  linear_categorical = list(graph = g_cat, formula = ~cover, factory = loglinear_conductance),
  linear_mixed = list(graph = g_mix, formula = ~x + cover + z, factory = loglinear_conductance),
  linear_masked = list(graph = g_mask, formula = ~x + z, factory = loglinear_conductance),
  spline_numeric = list(graph = g, formula = ~s(x, df = 3) + z, factory = smooth_loglinear_conductance),
  spline_mixed = list(graph = g_mix, formula = ~s(x, df = 3) + cover + z, factory = smooth_loglinear_conductance),
  gaussian_numeric = list(graph = g, formula = ~x + z, factory = g_gauss)
)
info <- function(fit) paste0("outer=", fit$convergence$code, " (", fit$convergence$message,
                            "), nuisance=", fit$fit$subproblem$convergence,
                            ", no_structure=", fit$fit$no_structure_boundary,
                            ", logLik=", number(fit$loglik), ", theta=", number(coef(fit)))
summary_info <- function(x) {
  cols <- function(y) if (is.null(y)) "none" else paste(dim(y), collapse = "x")
  paste0("theta ", cols(x$ztable), ", phi ", cols(x$phi_table),
         ", sigma ", if (is.null(x$sigma_table)) 0L else nrow(x$sigma_table),
         ", IBE ", nrow(x$ibe_ratio), ", theta SE ", number(x$ztable[, "Std. Error"]))
}
model_fixture <- function(config) {
  f <- suppressWarnings(config$factory(config$formula, config$graph$x))
  ti <- attr(f, "default")
  beta <- !grepl("^sigma\\.", names(ti))
  ti[beta] <- rep(c(0.85, -0.48, 0.57, -0.32), length.out = sum(beta))
  te <- internal(".conductance_model_to_external")(ti, f)
  n <- length(cells)
  E <- as.matrix(terradish_algorithm(f, leastsquares, config$graph, diag(n), ti,
                                      objective = FALSE, gradient = FALSE,
                                      hessian = FALSE, partial = FALSE)$covariance)
  set.seed(883L)
  noise <- matrix(rnorm(n * 4), n, 4)
  site <- rnorm(n, sd = 0.07)
  e <- matrix(rnorm(n * n, sd = 0.035), n)
  r <- dist_from_cov(E)
  S <- 0.8 * E + 0.08 * diag(n) + 0.075 * K + 0.0025 * tcrossprod(noise)
  S_plain <- S - 0.075 * K
  D_plain <- 0.12 + 0.7 * r + outer(site, site, "+") + (e + t(e)) / 2
  D <- D_plain + 0.025 * attr(attr(cw, "kernel_covariates"), "distances")[, , 1]
  diag(D_plain) <- diag(D) <- 0
  responses <- list(LS = D_plain, MLPE = D_plain, MLPE_IBE = D,
                    CovWishart = S_plain, CovWishart_IBE = S,
                    GenWishart = dist_from_cov(S_plain),
                    GenWishart_IBE = dist_from_cov(S))
  list(responses = responses, theta = te, E = E)
}
fit_case <- function(config, fixture, family, ...) {
  S <- fixture$responses[[family]]
  form <- stats::reformulate(attr(terms(config$formula), "term.labels"), response = "S")
  terradish(form, config$graph, conductance_model = config$factory,
            measurement_model = families[[family]],
            nu = if (grepl("Wishart", family)) 800 else NULL, ...)
}

run_matrix <- function(path = "compatibility-results.tsv") {
  report$rows <- list()
  for (design in names(configurations)) {
    config <- configurations[[design]]
    fixture <- model_fixture(config)
    for (family in names(families)) {
      report$context <- paste(design, family, sep = "/")
      fit <- observe("terradish", fit_case(config, fixture, family, theta = fixture$theta,
        optimizer = "auto"), info)
      if (is.null(fit)) {
        checkpoint(path)
        next
      }
      observe("print", capture.output(print(fit)), function(x) paste(length(x), "lines"))
      observe("summary", summary(fit), summary_info)
      observe("print(summary)", capture.output(print(summary(fit))), function(x) paste(length(x), "lines"))
      observe("coef", coef(fit), inspect_numeric)
      observe("vcov", vcov(fit), inspect_numeric)
      observe("confint", confint(fit), inspect_numeric)
      observe("nobs", nobs(fit), inspect_numeric)
      observe("logLik/AIC/BIC", c(as.numeric(logLik(fit)), AIC(fit), BIC(fit)), inspect_numeric)
      observe("fitted(response)", fitted(fit), inspect_numeric)
      observe("fitted(distance)", fitted(fit, "distance"), inspect_numeric)
      observe("fitted(covariance)", fitted(fit, "covariance"), inspect_numeric)
      observe("residuals", residuals(fit), inspect_numeric)
      observe("simulate", simulate(fit, nsim = 2, seed = 2), inspect_numeric)
      observe("conductance", conductance(config$graph, fit), inspect_numeric)
      for (type in c("fit", "surface", "marginal", "marginal_response")) {
        observe(paste0("plot(", type, ")"),
                plot(fit, type = type, data = config$graph, n = 4), inspect_plot)
      }
      observe("IBE ratio", terradish_ibe_ratio(fit), function(x) paste(nrow(x), "rows"))
      observe("summary(slim)", summary(slim_terradish(fit)), summary_info)
      observe("plot(fit, slim)", plot(slim_terradish(fit), type = "fit"), inspect_plot)
      if (design == "gaussian_numeric") {
        observe("gaussian_scale_summary", gaussian_scale_summary(fit),
                function(x) paste(nrow(x), "rows"))
        observe("plot(sigma)", plot(fit, type = "sigma", n = 20), inspect_plot)
      }
      checkpoint(path)
    }
  }
  results <- do.call(rbind, report$rows)
  print(with(results, table(method, status)))
  print(sessionInfo())
  failures <- results[results$status != "returned", ]
  if (nrow(failures))
    print(failures, row.names = FALSE)
  fits <- results[results$method == "terradish", ]
  converged <- sum(grepl("^outer=0 \\(.*\\), nuisance=0,", fits$detail))
  cat("Fits converged in both optimizations:", converged, "of", nrow(fits), "\n")
  stopifnot(
    nrow(results) == 1092L,
    length(unique(results$context)) == length(configurations) * length(families),
    nrow(failures) == 0L,
    # 46 of the 49 fits converged on every runtime checked when this matrix was
    # introduced. Fewer would mean a fitting regression.
    converged >= 46L
  )
  invisible(results)
}

if (sys.nframe() == 0L)
  run_matrix(if (length(args) >= 2L) args[2L] else "compatibility-results.tsv")
