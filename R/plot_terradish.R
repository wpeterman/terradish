#' Plot a fitted model: fit, surface, marginal curves, and smoothing kernels
#'
#' Five plot types for objects returned by \code{\link{terradish}}. The
#' default type, \code{"marginal_response"}, and the \code{"surface"} and
#' \code{"marginal"} types need the graph, so call
#' \code{plot(fit, data = surface)}. \code{plot(fit)} alone, with neither
#' \code{type} nor \code{data}, shows the \code{"fit"} plot instead and says
#' so in a message. A type that needs the graph and is requested explicitly
#' without \code{data} stops with an error. Only \code{type = "fit"} and
#' \code{type = "sigma"} work without \code{data}.
#' \describe{
#'   \item{\code{"fit"}}{Observed vs. fitted response values. Distance-response
#'     models are shown as pairwise genetic distance against fitted resistance
#'     distance; covariance-response models such as
#'     \code{\link{wishart_covariance}} are shown as observed genetic covariance
#'     against fitted genetic covariance.}
#'   \item{\code{"surface"}}{Fitted conductance surface with asymptotic confidence
#'     interval bounds, displayed in three side-by-side panels.}
#'   \item{\code{"marginal"}}{Marginal association of each raster covariate with
#'     conductance, varying one covariate at a time while averaging over the
#'     observed values of all other model covariates, with a pointwise
#'     confidence band (95\% by default; see \code{quantile}) via the delta
#'     method. For Gaussian scale-aware
#'     conductance models, these curves are conditional on the fitted
#'     \code{sigma} values and are shown on the smoothed covariate scale. For
#'     spline-expanded conductance models from
#'     \code{\link{smooth_loglinear_conductance}}, panels are shown against the
#'     original covariate named inside each \code{s()} term rather than against
#'     the individual basis columns.}
#'   \item{\code{"marginal_response"}}{Approximate response-scale marginal
#'     associations obtained by mapping the marginal conductance curve through the
#'     fitted measurement-model mean and adding predictive bands that combine
#'     \code{theta} uncertainty, conditional \code{phi} uncertainty, and the
#'     residual variance implied by \code{tau} for distance-response models.
#'     Covariance-response fits from \code{\link{wishart_covariance}} are shown
#'     as the average fitted genetic covariance over the modeled lower triangle.
#'     For Gaussian scale-aware conductance models, the predictive bands are
#'     likewise conditional on the fitted \code{sigma} values. Each curve sets
#'     one covariate to a common value in every cell. In a model with a
#'     single covariate this makes conductance uniform, so the curve is the
#'     \code{"marginal"} conductance curve inverted and rescaled; the plot is
#'     most informative when other covariates still vary across the
#'     landscape.}
#'   \item{\code{"sigma"}}{For Gaussian scale-aware conductance models, plots
#'     the fitted Gaussian kernel against distance for each \code{sigma} term,
#'     with a dashed line at the fitted distance containing 90\% of
#'     the one-dimensional kernel mass and a shaded interval from the Wald
#'     confidence interval of that kernel-mass distance. These distances
#'     summarize the fitted smoothing kernel and are not movement or dispersal
#'     distances.}
#' }
#'
#' For \code{type = "surface"}, \code{"marginal"}, and
#' \code{"marginal_response"}, optional support-constrained evaluation can be
#' requested with \code{support = "focal"} to clamp selected covariates to
#' empirical focal-site support before prediction.
#'
#' @param x A fitted \code{terradish} object.
#' @param type One of \code{"marginal_response"} (default), \code{"fit"},
#'   \code{"surface"}, \code{"marginal"}, or \code{"sigma"}.
#' @param data The \code{terradish_graph} used when fitting \code{x}. Required
#'   for \code{type = "surface"}, \code{type = "marginal"}, and
#'   \code{type = "marginal_response"}; these types stop with an error when
#'   they are requested explicitly and \code{data} is missing. When both
#'   \code{type} and \code{data} are omitted, the \code{"fit"} plot is drawn
#'   with a message.
#' @param covariates Optional \code{SpatRaster} of covariates on their
#'   \strong{original (unscaled)} scale. When supplied for
#'   \code{type = "marginal"}, the x-axis of each panel is back-transformed to
#'   the original units using the corresponding per-layer offset and divisor.
#'   Layer names must match the covariate names used in the model formula.
#' @param marginal_covariates Optional character vector used with
#'   \code{type = "marginal"} or \code{type = "marginal_response"} to plot only
#'   selected covariate panels. Values should usually be raw formula variable
#'   names such as \code{"altitude"}; displayed panel labels are also accepted.
#' @param conductance_model Optional conductance model factory used when fitting
#'   \code{x}. When omitted, \code{plot()} first tries to reuse the fitted
#'   conductance model stored in \code{x}; if that is unavailable, it falls back
#'   to \code{\link{loglinear_conductance}}. Gaussian scale-aware fits reuse the
#'   fitted conductance model automatically.
#' @param distance_per_map_unit Optional positive scalar used by
#'   \code{type = "sigma"} to convert map units into a user-facing distance
#'   unit such as kilometers.
#' @param distance_unit Optional label used with
#'   \code{distance_per_map_unit} for \code{type = "sigma"}.
#' @param quantile Confidence level for interval bands. Default \code{0.95}.
#'   This is the quantity that \code{confint()} calls \code{level}.
#' @param n Number of evaluation points for each marginal-association curve.
#'   Defaults to \code{100} for \code{"marginal_response"} (each point
#'   requires a full Laplacian solve) and \code{200} for \code{"marginal"}.
#'   Supply an explicit integer to override.
#' @param support Optional support constraint used for
#'   \code{type = "surface"}, \code{"marginal"}, and
#'   \code{"marginal_response"}. Use \code{"none"} (default) to evaluate over
#'   the full graph covariate domain, or \code{"focal"} to constrain selected
#'   covariates to the empirical support at focal sampling cells
#'   (\code{data$demes}).
#' @param support_probs Optional length-2 probability vector used with
#'   \code{support = "focal"} to define clamping bounds from focal-cell
#'   quantiles. The default \code{c(0, 1)} uses the focal min/max; for robust
#'   trimming, values like \code{c(0.01, 0.99)} are often useful.
#' @param clamp_covariates Optional character vector of covariate names to clamp
#'   when \code{support = "focal"}. Defaults to all numeric covariates used by
#'   each plot type.
#' @param ... For \code{type = "fit"}, the base-style arguments
#'   \code{xlab}, \code{ylab}, \code{main}, \code{pch}, \code{cex}, and
#'   \code{col}; anything else is passed to the point layer
#'   (\code{ggplot2::geom_point()}). Ignored for the other types.
#'
#' @return
#' A plot object that is returned visibly so base R auto-printing works as
#' expected:
#' \itemize{
#'   \item \code{"fit"}: a \code{ggplot} object with observed-vs-fitted
#'     pairwise distances or genetic covariance, according to the response model.
#'   \item \code{"surface"}, \code{"marginal"}, \code{"marginal_response"},
#'     and \code{"sigma"}: either a single \code{ggplot} object (one panel) or
#'     a named list of \code{ggplot} objects (multiple panels), with one plot
#'     per panel/covariate.
#' }
#'
#' @section Worked examples:
#' \code{vignette("v01-getting-started", package = "terradish")},
#' \code{vignette("v07-gaussian-scale-optimization", package = "terradish")},
#' \code{vignette("v06-spline-conductance", package = "terradish")}.
#'
#' @seealso \code{\link{terradish}}, \code{\link{conductance}},
#'   \code{\link{fitted.terradish}}, \code{\link{loglinear_conductance}},
#'   \code{\link{smooth_loglinear_conductance}}
#'
#' @examples
#' \donttest{
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' coords <- terra::unwrap(melip.coords)
#' names(covariates) <- c("altitude", "forestcover")
#' # Coarsened so the example runs quickly; name layers, then scale.
#' covariates <- scale_covariates(terra::aggregate(covariates, fact = 3,
#'                                                 na.rm = TRUE))
#' # Keep one site per raster cell (some melip sites share a cell).
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' coords <- coords[keep]
#' Fst <- melip.Fst[keep, keep]
#' surface <- conductance_surface(covariates, coords)
#'
#' fit <- terradish(Fst ~ altitude + forestcover, surface,
#'                  measurement_model = mlpe)
#'
#' # The default type needs the graph: approximate response-scale marginal
#' # associations with predictive bands.
#' plot(fit, data = surface)
#'
#' # Observed vs. fitted pairwise genetic distances (no graph needed).
#' # plot(fit) with no other arguments draws this plot and says so.
#' plot(fit, type = "fit")
#'
#' # Fitted conductance surface with 95% CI (three-panel figure)
#' plot(fit, type = "surface", data = surface)
#'
#' # Marginal-association plots. Because the layers were scaled with
#' # scale_covariates(), the x-axes are back-transformed to original units.
#' plot(fit, type = "marginal", data = surface)
#'
#' # Gaussian scale-aware fits also accept type = "sigma", which draws the
#' # fitted smoothing kernels. The gaussian_smoothed_loglinear_conductance()
#' # help page runs that plot.
#' }
#'
#' @name plot.terradish
#' @method plot terradish
#' @importFrom ggplot2 aes coord_equal element_blank element_line element_rect element_text geom_abline geom_line geom_point geom_raster geom_rect geom_ribbon geom_rug geom_text geom_vline ggplot labs margin scale_fill_gradientn scale_x_continuous scale_y_continuous theme theme_bw
#' @importFrom stats lm
#' @importFrom terra global values
#' @export
plot.terradish <- function(x,
                            type = c("marginal_response", "fit", "surface",
                                     "marginal", "sigma"),
                            data = NULL,
                            covariates = NULL,
                            marginal_covariates = NULL,
                            conductance_model = NULL,
                            distance_per_map_unit = NULL,
                            distance_unit = NULL,
                            quantile = 0.95,
                            n = NULL,
                            support = c("none", "focal"),
                            support_probs = c(0, 1),
                            clamp_covariates = NULL,
                            ...)
{
  # The default type needs the graph. When neither `type` nor `data` was
  # supplied, fall back to the fit plot, which needs no graph. A type that
  # was requested explicitly keeps its usual error when `data` is missing.
  default_type <- missing(type)
  type <- match.arg(type)
  if (default_type && is.null(data))
  {
    message("`data` was not supplied, so plot() shows type = \"fit\". ",
            "Pass the fitted graph as `data` for the default marginal-response plot.")
    type <- "fit"
  }
  support <- match.arg(support)
  if (!identical(type, "fit"))
  {
    .terradish_require_submodels(x, paste0("plot(type = \"", type, "\")"))
    conductance_model <- .resolve_plot_conductance_model(x, conductance_model)
  }
  n <- as.integer(if (is.null(n))
    if (identical(type, "marginal_response")) 100L else 200L
  else
    n)
  out <- switch(type,
                fit      = .plot_terradish_fit(x, ...),
                surface  = .plot_terradish_surface(x, data, quantile,
                                                   support = support,
                                                   support_probs = support_probs,
                                                   clamp_covariates = clamp_covariates),
                sigma    = .plot_terradish_sigma(x, quantile, n,
                                                 distance_per_map_unit = distance_per_map_unit,
                                                 distance_unit = distance_unit),
                marginal = .plot_terradish_marginal(x, data, covariates,
                                                    conductance_model, quantile, n,
                                                    marginal_covariates = marginal_covariates,
                                                    support = support,
                                                    support_probs = support_probs,
                                                    clamp_covariates = clamp_covariates),
                marginal_response = .plot_terradish_marginal(x, data, covariates,
                                                             conductance_model, quantile, n,
                                                             response_scale = TRUE,
                                                             marginal_covariates = marginal_covariates,
                                                             support = support,
                                                             support_probs = support_probs,
                                                             clamp_covariates = clamp_covariates)
  )
  out
}

#' Legacy radish plot method
#'
#' Deprecated S3 method retained so legacy \code{"radish"} fit objects still
#' dispatch to \code{\link{plot.terradish}}.
#'
#' @param x A fitted legacy \code{radish} object.
#' @param ... Additional graphical parameters.
#' @name legacy_radish_plot_method
#' @seealso \code{\link{radish_compatibility}}
#' @inherit plot.terradish return
#' @keywords internal
NULL

#' @rdname legacy_radish_plot_method
#' @method plot radish
#' @export
plot.radish <- function(x, ...) plot.terradish(x, ...)

.resolve_plot_conductance_model <- function(fit, conductance_model)
{
  if (!is.null(fit$submodels$f_internal) &&
      isTRUE(attr(fit$submodels$f_internal, "smooth_loglinear", exact = TRUE)) &&
      (is.null(conductance_model) || identical(conductance_model, smooth_loglinear_conductance) ||
       isTRUE(attr(conductance_model, "smooth_loglinear", exact = TRUE))))
    return(attr(fit$submodels$f_internal, "plot_factory", exact = TRUE))
  if (!is.null(conductance_model))
    return(conductance_model)

  .terradish_require_submodels(fit, "Conductance-model plotting")

  fitted_model <- fit$submodels$f_internal
  plot_factory <- attr(fitted_model, "plot_factory", exact = TRUE)
  if (inherits(plot_factory,
               c("terradish_conductance_model_factory",
                 "radish_conductance_model_factory")))
    return(plot_factory)

  if (inherits(fitted_model,
               c("terradish_conductance_model", "radish_conductance_model")) &&
      isTRUE(attr(fitted_model, "gaussian_scale", exact = TRUE)))
    return(fitted_model)

  loglinear_conductance
}

.conductance_factory_uses_log_link <- function(conductance_model_factory)
{
  identical(conductance_model_factory, loglinear_conductance) ||
    identical(conductance_model_factory, smooth_loglinear_conductance) ||
    identical(attr(conductance_model_factory, "link", exact = TRUE), "log")
}

.fit_uses_covariance_response <- function(fit)
{
  identical(fit$submodels$g, wishart_covariance) ||
    (!is.null(fit$fit$response) &&
       is.matrix(fit$fit$response) &&
       any(abs(diag(fit$fit$response)) > sqrt(.Machine$double.eps)))
}

.terradish_plot_number <- function(x)
{
  x[abs(x) < sqrt(.Machine$double.eps)] <- 0
  prettyNum(format(x, digits = 3, trim = TRUE, scientific = FALSE),
            big.mark = ",")
}

.terradish_plot_theme <- function()
{
  theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.4),
      axis.line = element_blank(),
      axis.ticks = element_line(colour = "black", linewidth = 0.35),
      axis.text = element_text(colour = "black", size = 9),
      axis.title = element_text(colour = "black", size = 11, face = "bold"),
      axis.title.x = element_text(margin = margin(t = 7)),
      axis.title.y = element_text(margin = margin(r = 7)),
      strip.background = element_rect(fill = "white", colour = NA),
      strip.text = element_text(colour = "black", size = 10),
      plot.title = element_text(colour = "black", size = 11, hjust = 0),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.key = element_rect(fill = "white", colour = NA)
    )
}

.finalize_panel_plots <- function(plots)
{
  if (length(plots) == 1L)
    plots[[1L]]
  else
    structure(plots, class = c("terradish_plot_list", "list"))
}

#' Print terradish panel plot lists
#'
#' Internal helper used so multi-panel terradish plot objects auto-print to the
#' active graphics device without printing list structure to the console.
#'
#' @param x A \code{terradish_plot_list} object.
#' @param ... Unused.
#' @return The input \code{x}, a \code{terradish_plot_list} containing named
#'   \code{ggplot} panels, returned invisibly. Each panel is printed to the
#'   active graphics device for its graphical side effect.
#' @keywords internal
#' @method print terradish_plot_list
#' @export
print.terradish_plot_list <- function(x, ...)
{
  for (plot_i in unname(x))
    print(plot_i)
  invisible(x)
}

.normalize_support_probs <- function(support_probs)
{
  if (length(support_probs) != 2L || any(!is.finite(support_probs)))
    stop("`support_probs` must be a length-2 numeric vector with finite values.",
         call. = FALSE)

  support_probs <- as.numeric(support_probs)
  if (any(support_probs < 0 | support_probs > 1))
    stop("`support_probs` values must lie in [0, 1].", call. = FALSE)
  if (support_probs[1] > support_probs[2])
    stop("`support_probs[1]` must be <= `support_probs[2]`.", call. = FALSE)
  support_probs
}

.support_rows <- function(data, support = c("none", "focal"))
{
  support <- match.arg(support)
  n <- nrow(data$x)
  if (identical(support, "none"))
    return(seq_len(n))

  idx <- sort(unique(as.integer(data$demes)))
  idx <- idx[is.finite(idx) & idx >= 1L & idx <= n]
  if (!length(idx))
    stop("Could not resolve focal support rows from `data$demes`.", call. = FALSE)
  idx
}

.clamp_graph_covariates <- function(data,
                                    support = c("none", "focal"),
                                    support_probs = c(0, 1),
                                    clamp_covariates = NULL)
{
  support <- match.arg(support)
  if (identical(support, "none"))
    return(data)

  support_probs <- .normalize_support_probs(support_probs)
  rows <- .support_rows(data, support = support)
  out <- data

  if (is.null(clamp_covariates))
    clamp_covariates <- names(out$x)
  clamp_covariates <- intersect(unique(as.character(clamp_covariates)),
                                names(out$x))
  if (!length(clamp_covariates))
    stop("No `clamp_covariates` matched `data$x` column names.", call. = FALSE)

  is_num <- vapply(out$x[, clamp_covariates, drop = FALSE], is.numeric, logical(1))
  if (any(!is_num))
  {
    warning("Skipping non-numeric clamp covariates: ",
            paste(clamp_covariates[!is_num], collapse = ", "),
            call. = FALSE)
    clamp_covariates <- clamp_covariates[is_num]
  }
  if (!length(clamp_covariates))
    stop("No numeric clamp covariates were available after filtering.", call. = FALSE)

  for (nm in clamp_covariates)
  {
    focal_vals <- out$x[rows, nm]
    limits <- stats::quantile(focal_vals,
                              probs = support_probs,
                              na.rm = TRUE,
                              names = FALSE)
    if (any(!is.finite(limits)))
      stop("Support bounds are non-finite for covariate `", nm, "`.",
           call. = FALSE)

    limits <- sort(as.numeric(limits))
    out$x[[nm]] <- pmin(pmax(out$x[[nm]], limits[1]), limits[2])
  }

  attr(out, "support_clamp") <- list(
    support = support,
    support_probs = support_probs,
    clamp_covariates = clamp_covariates
  )
  out
}

.select_marginal_covariates <- function(requested, available,
                                        labels = NULL,
                                        what = "marginal_covariates")
{
  if (is.null(requested))
    return(available)

  requested <- unique(as.character(requested))
  if (!length(requested))
    return(available)

  if (is.null(labels))
    labels <- available

  matched <- available[available %in% requested | labels %in% requested]
  missing <- setdiff(requested, c(available, labels))
  if (length(missing) > 0)
    stop("Unknown `", what, "` value(s): ",
         paste(missing, collapse = ", "),
         ". Available panels are: ",
         paste(available, collapse = ", "),
         call. = FALSE)

  matched
}

.plot_terradish_sigma <- function(fit, quantile, n,
                                  distance_per_map_unit = NULL,
                                  distance_unit = NULL)
{
  info <- attr(fit$submodels$f, "gaussian_scale_info", exact = TRUE)
  if (is.null(info))
    stop('plot(type = "sigma") is only available for Gaussian scale-aware conductance models.',
         call. = FALSE)

  sigma_table <- suppressWarnings(
    gaussian_scale_summary(
      fit,
      distance_per_map_unit = distance_per_map_unit,
      distance_unit = distance_unit
    )
  )
  sigma_names <- paste0("sigma.", sigma_table$covariate)
  vcov_theta <- .safe_hessian_inverse(fit$fit$hessian)
  if (is.null(rownames(vcov_theta)) || is.null(colnames(vcov_theta)))
    dimnames(vcov_theta) <- list(names(coef(fit)), names(coef(fit)))

  sigma_se <- sqrt(pmax(diag(vcov_theta)[sigma_names], 0))
  z_ci <- qnorm((1 + quantile) / 2)
  sigma_lower <- pmax(sigma_table$sigma - z_ci * sigma_se, sigma_table$sigma_lower)
  sigma_upper <- pmin(sigma_table$sigma + z_ci * sigma_se, sigma_table$sigma_upper)

  kernel_mass <- 0.9
  z_mass <- qnorm((1 + kernel_mass) / 2)
  distance_scale <- if (is.null(distance_per_map_unit)) 1 else distance_per_map_unit
  distance_label <- if (is.null(distance_unit)) "map units" else distance_unit
  sigma_plot <- sigma_table$sigma * distance_scale
  sigma_lower_plot <- sigma_lower * distance_scale
  sigma_upper_plot <- sigma_upper * distance_scale
  effective_distance <- z_mass * sigma_plot
  effective_lower <- z_mass * sigma_lower_plot
  effective_upper <- z_mass * sigma_upper_plot

  axis_95_plot <- sigma_table$axis_95 * distance_scale
  x_max <- pmax(effective_upper * 1.25, sigma_plot * 4, axis_95_plot)
  x_max[!is.finite(x_max) | x_max <= 0] <- pmax(sigma_plot, 1)

  curve_data <- do.call(rbind, lapply(seq_len(nrow(sigma_table)), function(i) {
    x_seq <- seq(0, x_max[i], length.out = as.integer(n))
    data.frame(
      covariate = sigma_table$covariate[i],
      distance = x_seq,
      weight = dnorm(x_seq, mean = 0, sd = sigma_plot[i])
    )
  }))

  summary_data <- data.frame(
    covariate = sigma_table$covariate,
    distance = effective_distance,
    distance_lower = effective_lower,
    distance_upper = effective_upper,
    sigma = sigma_plot,
    sigma_lower = sigma_lower_plot,
    sigma_upper = sigma_upper_plot,
    stringsAsFactors = FALSE
  )

  panel_ymax <- tapply(curve_data$weight, curve_data$covariate, max)
  summary_data$ymax <- unname(panel_ymax[as.character(summary_data$covariate)])
  summary_data$label_y <- summary_data$ymax * 0.98
  summary_data$label <- sprintf(
    "sigma = %.2f %s\neffective 90%% = %.2f %s\n%.0f%% CI: [%.2f, %.2f] %s",
    summary_data$sigma, distance_label,
    summary_data$distance, distance_label,
    round(quantile * 100),
    summary_data$distance_lower, summary_data$distance_upper,
    distance_label
  )

  plots <- lapply(seq_len(nrow(summary_data)), function(i) {
    covariate_i <- summary_data$covariate[i]
    curve_i <- curve_data[curve_data$covariate == covariate_i, , drop = FALSE]
    summary_i <- summary_data[i, , drop = FALSE]

    ggplot(curve_i, aes(x = distance, y = weight)) +
      geom_rect(data = summary_i,
                aes(xmin = distance_lower, xmax = distance_upper,
                    ymin = -Inf, ymax = Inf),
                inherit.aes = FALSE, fill = "grey80", alpha = 0.5) +
      geom_line(linewidth = 0.7, colour = "black") +
      geom_vline(data = summary_i, aes(xintercept = distance),
                 inherit.aes = FALSE, colour = "#d95f02",
                 linewidth = 0.6, linetype = "dashed") +
      geom_text(data = summary_i,
                aes(x = Inf, y = label_y, label = label),
                inherit.aes = FALSE, hjust = 1.02, vjust = 1,
                size = 3) +
      scale_x_continuous(labels = .terradish_plot_number) +
      scale_y_continuous(labels = .terradish_plot_number) +
      labs(title = covariate_i,
           x = paste0("Distance (", distance_label, ")"),
           y = "Weight") +
      .terradish_plot_theme()
  })
  names(plots) <- summary_data$covariate
  .finalize_panel_plots(plots)
}


# ---- internal helpers -------------------------------------------------------

# Observed vs. fitted plot
.plot_terradish_fit <- function(fit,
                                 xlab = NULL,
                                 ylab = NULL,
                                 main = "",
                                 pch = 19,
                                 cex  = 0.6,
                                 col  = "#00000099",
                                 ...)
{
  obs <- fit$fit$response
  if (.fit_uses_covariance_response(fit))
  {
    pred <- fitted(fit, "response")
    keep <- lower.tri(obs, diag = TRUE)
    if (is.null(xlab))
      xlab <- "Genetic covariance (fitted)"
    if (is.null(ylab))
      ylab <- "Genetic covariance (observed)"
  }
  else
  {
    pred <- fitted(fit, "distance")
    keep <- lower.tri(obs)
    if (is.null(xlab))
      xlab <- "Resistance distance (fitted)"
    if (is.null(ylab))
      ylab <- "Genetic distance (observed)"
  }

  # Use one matrix triangle to avoid duplicate symmetric values. For covariance
  # responses, keep the diagonal because it is part of the modeled response.
  obs_v  <- obs[keep]
  pred_v <- pred[keep]
  plot_data <- data.frame(observed = obs_v, fitted = pred_v)
  lm_fit <- lm(observed ~ fitted, data = plot_data)

  ggplot(plot_data, aes(x = fitted, y = observed)) +
    geom_point(colour = col, shape = pch, size = 1.5 * cex, ...) +
    geom_abline(intercept = unname(coef(lm_fit)[1]),
                slope = unname(coef(lm_fit)[2]),
                colour = "steelblue", linewidth = 0.8) +
    scale_x_continuous(labels = .terradish_plot_number) +
    scale_y_continuous(labels = .terradish_plot_number) +
    labs(x = xlab, y = ylab, title = main) +
    .terradish_plot_theme()
}


# Conductance surface + CI
.plot_terradish_surface <- function(fit, data, quantile,
                                    support = c("none", "focal"),
                                    support_probs = c(0, 1),
                                    clamp_covariates = NULL)
{
  if (is.null(data) || !inherits(data, c("terradish_graph", "radish_graph")))
    stop('plot(type = "surface") requires `data`: ',
         'supply the terradish_graph used for fitting.',
         call. = FALSE)

  if (.no_structure_boundary(fit$fit) || is.null(fit$mle$theta))
    stop("Cannot plot conductance surface: no conductance parameters ",
         "estimated (IBD or boundary model).",
         call. = FALSE)

  cond  <- conductance(data, fit,
                       quantile = quantile,
                       support = support,
                       support_probs = support_probs,
                       clamp_covariates = clamp_covariates)
  q_pct <- round(100 * quantile)

  lower_nm <- paste0("lower", q_pct)
  upper_nm <- paste0("upper", q_pct)

  # shared color range across all three panels
  clim <- range(values(cond[[lower_nm]]),
                values(cond[[upper_nm]]),
                na.rm = TRUE)

  panel_names <- c("Fitted conductance",
                   paste0("Lower ", q_pct, "% CI"),
                   paste0("Upper ", q_pct, "% CI"))

  plots <- lapply(seq_along(panel_names), function(i) {
    layer_name <- c("est", lower_nm, upper_nm)[i]
    panel_name <- panel_names[i]
    layer_data <- as.data.frame(cond[[layer_name]], xy = TRUE, na.rm = TRUE)
    names(layer_data)[3] <- "conductance"

    ggplot(layer_data, aes(x = x, y = y, fill = conductance)) +
      geom_raster() +
      coord_equal(expand = FALSE) +
      scale_fill_gradientn(colours = terrain.colors(100), limits = clim,
                           name = "Conductance") +
      scale_x_continuous(labels = .terradish_plot_number) +
      scale_y_continuous(labels = .terradish_plot_number) +
      labs(title = panel_name, x = NULL, y = NULL) +
      .terradish_plot_theme()
  })
  names(plots) <- panel_names
  .finalize_panel_plots(plots)
}

.marginal_back_transform <- function(plot_vars, x_data, data_stack, covariates)
{
  if (is.null(covariates))
  {
    if (is.null(data_stack))
      return(NULL)

    scale_meta <- attr(data_stack, "terradish_scale")
    if (is.null(scale_meta))
      return(NULL)

    matched <- intersect(plot_vars, names(scale_meta))
    if (length(matched) == 0)
      return(NULL)

    out <- lapply(matched, function(nm) {
      list(intercept = unname(scale_meta[[nm]][["center"]]),
           slope = unname(scale_meta[[nm]][["scale"]]),
           label = paste0(nm, " (original scale)"),
           rug = unname(scale_meta[[nm]][["center"]] +
                        scale_meta[[nm]][["scale"]] * x_data[[nm]]))
    })
    names(out) <- matched
    return(out)
  }

  covariates <- .as_spatraster(covariates)
  matched <- intersect(plot_vars, names(covariates))
  if (length(matched) == 0)
  {
    warning("No names in `covariates` match model covariate names; ",
            "x-axis will show scaled values.",
            call. = FALSE)
    return(NULL)
  }

  out <- lapply(matched, function(nm) {
    if (!is.null(data_stack) &&
        inherits(data_stack, "SpatRaster") &&
        nm %in% names(data_stack) &&
        ncell(data_stack[[nm]]) == ncell(covariates[[nm]]))
    {
      scaled_values <- values(data_stack[[nm]], dataframe = FALSE)[, 1]
      original_values <- values(covariates[[nm]], dataframe = FALSE)[, 1]
      keep <- is.finite(scaled_values) & is.finite(original_values)
      if (sum(keep) >= 2L && sd(scaled_values[keep]) > 0)
      {
        map_fit <- lm(original_values[keep] ~ scaled_values[keep])
        return(list(intercept = unname(coef(map_fit)[1]),
                    slope = unname(coef(map_fit)[2]),
                    label = paste0(nm, " (original scale)"),
                    rug = unname(coef(map_fit)[1] +
                                 coef(map_fit)[2] * x_data[[nm]])))
      }
    }

    bt_mean <- global(covariates[[nm]], "mean", na.rm = TRUE)[[1]]
    bt_sd <- global(covariates[[nm]], "sd", na.rm = TRUE)[[1]]
    list(intercept = bt_mean,
         slope = bt_sd,
         label = paste0(nm, " (original scale)"),
         rug = x_data[[nm]] * bt_sd + bt_mean)
  })
  names(out) <- matched
  out
}

.marginal_effect_summary <- function(formula, x_data, x_seq, covariate,
                                     conductance_model_factory, theta,
                                     vcov_theta, quantile)
{
  z <- qnorm((1 + quantile) / 2)
  estimates <- lower <- upper <- numeric(length(x_seq))

  for (i in seq_along(x_seq))
  {
    eval_data <- x_data
    eval_data[[covariate]] <- x_seq[i]

    # Append the original data so the temporary model matrix is full rank even
    # when the focal covariate is constant over the prediction block.
    eval_data <- rbind(eval_data, x_data)

    cond_fn <- conductance_model_factory(formula, eval_data)
    cond_vals <- cond_fn(theta)
    keep <- seq_len(nrow(x_data))

    if (.conductance_factory_uses_log_link(conductance_model_factory))
    {
      eta <- log(cond_vals$conductance[keep])
      eta_hat <- mean(eta)
      grad_i <- vapply(seq_along(theta),
                       function(k) mean(cond_vals$df__dtheta(k)[keep] /
                                          cond_vals$conductance[keep]),
                       numeric(1))
      se_i <- sqrt(max(drop(t(grad_i) %*% vcov_theta %*% grad_i), 0))

      estimates[i] <- exp(eta_hat)
      lower[i] <- exp(eta_hat - z * se_i)
      upper[i] <- exp(eta_hat + z * se_i)
    }
    else
    {
      estimates[i] <- mean(cond_vals$conductance[keep])
      grad_i <- vapply(seq_along(theta),
                       function(k) mean(cond_vals$df__dtheta(k)[keep]),
                       numeric(1))
      se_i <- sqrt(max(drop(t(grad_i) %*% vcov_theta %*% grad_i), 0))

      lower[i] <- max(estimates[i] - z * se_i, 0)
      upper[i] <- estimates[i] + z * se_i
    }
  }

  data.frame(est = estimates, lower = pmin(lower, upper), upper = pmax(lower, upper))
}

.marginal_response_components <- function(fit)
{
  phi <- c(fit$fit$phi[, 1])
  if (.fit_uses_covariance_response(fit))
  {
    if (length(phi) == 0 || !all(c("tau", "sigma") %in% names(phi)))
      stop('plot(type = "marginal_response") requires covariance-response ',
           'measurement models to expose `tau` and `sigma` nuisance ',
           'parameters.',
           call. = FALSE)

    return(list(type = "covariance",
                tau = unname(phi["tau"]),
                sigma = unname(phi["sigma"]),
                vcov_phi = .safe_hessian_inverse(fit$fit$phi_hessian)))
  }

  if (length(phi) == 0 || !all(c("alpha", "beta", "tau") %in% names(phi)))
    stop('plot(type = "marginal_response") currently requires a ',
         'regression-style measurement model with nuisance parameters ',
         '`alpha`, `beta`, and `tau`.',
         call. = FALSE)

  vcov_phi <- .safe_hessian_inverse(fit$fit$phi_hessian)
  grad_template <- numeric(length(phi))
  names(grad_template) <- names(phi)
  grad_template["alpha"] <- 1

  extra_coef <- setdiff(names(phi), c("alpha", "beta", "tau", "rho"))
  offset <- unname(phi["alpha"])

  if (length(extra_coef) > 0)
  {
    pairwise_covariates <- attr(fit$submodels$g, "pairwise_covariates")
    if (is.null(pairwise_covariates))
      stop('plot(type = "marginal_response") cannot infer endpoint-covariate ',
           'offsets for this measurement model.',
           call. = FALSE)

    z_means <- colMeans(.as_pairwise_covariate_matrix(pairwise_covariates))
    if (!all(extra_coef %in% names(z_means)))
      stop('plot(type = "marginal_response") found nuisance coefficients ',
           'without matching endpoint-covariate columns.',
           call. = FALSE)

    grad_template[extra_coef] <- z_means[extra_coef]
    offset <- offset + sum(phi[extra_coef] * z_means[extra_coef])
  }

  tau_var <- if ("tau" %in% rownames(vcov_phi))
    max(vcov_phi["tau", "tau"], 0)
  else
    0

  list(offset = offset,
       type = "distance",
       beta = unname(phi["beta"]),
       grad_template = grad_template,
       vcov_phi = vcov_phi,
       residual_var = exp(-unname(phi["tau"]) + 0.5 * tau_var))
}

.marginal_response_summary_covariance <- function(formula, x_data, x_seq,
                                                  covariate,
                                                  conductance_model_factory,
                                                  theta, vcov_theta,
                                                  response_components,
                                                  quantile, graph_data)
{
  z       <- qnorm((1 + quantile) / 2)
  N       <- nrow(x_data)
  n_focal <- length(graph_data$demes)
  n_resp  <- n_focal * (n_focal + 1L) / 2L
  estimates <- lower <- upper <- numeric(length(x_seq))

  # Average fitted covariance over the modeled lower triangle, including the
  # diagonal. Use a symmetric weight matrix because E is symmetric but the
  # Laplacian adjoint receives a full matrix gradient.
  W <- matrix(1 / (2 * n_resp), n_focal, n_focal)
  diag(W) <- 1 / n_resp
  Zn <- .graph_rhs(graph_data, N)
  solver_reuse_state <- NULL

  tau <- response_components$tau
  nugget <- exp(response_components$sigma)
  vcov_phi <- response_components$vcov_phi

  for (i in seq_along(x_seq))
  {
    eval_data <- x_data
    eval_data[[covariate]] <- x_seq[i]
    eval_data <- rbind(eval_data, x_data)
    keep <- seq_len(N)

    cond_fn <- conductance_model_factory(formula, eval_data)
    cond_vals <- cond_fn(theta)
    conductance <- cond_vals$conductance[keep]
    df__dtheta_mat <- .conductance_df_dtheta_matrix(cond_vals, theta)[keep, ,
                                                                      drop = FALSE]

    solver_state <- .terradish_solver_setup(
      graph_data, conductance,
      solver             = "direct",
      solver_reuse_state = solver_reuse_state
    )
    solve_result <- .terradish_solver_solve(solver_state, Zn)
    G  <- as.matrix(solve_result$solution)
    tG <- t(G)
    solver_reuse_state <- list(
      type      = "direct",
      factor    = solver_state$factor,
      signature = solver_state$signature
    )

    E_eval <- as.matrix(graph_rhs_crossprod(graph_data$demes, N, G))
    mean_E <- mean(E_eval[lower.tri(E_eval, diag = TRUE)])
    estimates[i] <- tau * mean_E + nugget * n_focal / n_resp

    W_dQnG <- (tau * W) %*% tG
    dl_dC  <- backpropagate_laplacian_to_conductance(W_dQnG, tG, graph_data$adj)
    grad_theta <- c(crossprod(df__dtheta_mat, c(dl_dC)))

    grad_phi <- numeric(nrow(vcov_phi))
    names(grad_phi) <- rownames(vcov_phi)
    if ("tau" %in% names(grad_phi))
      grad_phi["tau"] <- mean_E
    if ("sigma" %in% names(grad_phi))
      grad_phi["sigma"] <- nugget * n_focal / n_resp

    var_theta <- max(drop(t(grad_theta) %*% vcov_theta %*% grad_theta), 0)
    var_phi <- max(drop(t(grad_phi) %*% vcov_phi %*% grad_phi), 0)
    pred_se <- sqrt(var_theta + var_phi)

    lower[i] <- estimates[i] - z * pred_se
    upper[i] <- estimates[i] + z * pred_se
  }

  data.frame(est = estimates, lower = pmin(lower, upper), upper = pmax(lower, upper))
}

.marginal_response_summary <- function(formula, x_data, x_seq, covariate,
                                       conductance_model_factory, theta,
                                       vcov_theta, response_components,
                                       quantile, graph_data)
{
  if (identical(response_components$type, "covariance"))
    return(.marginal_response_summary_covariance(
      formula = formula,
      x_data = x_data,
      x_seq = x_seq,
      covariate = covariate,
      conductance_model_factory = conductance_model_factory,
      theta = theta,
      vcov_theta = vcov_theta,
      response_components = response_components,
      quantile = quantile,
      graph_data = graph_data
    ))

  z       <- qnorm((1 + quantile) / 2)
  N       <- nrow(x_data)
  n_focal <- length(graph_data$demes)
  estimates <- lower <- upper <- numeric(length(x_seq))

  # Analytical weight matrix for d(mean_R_ij)/d(E_kl).
  # mean_R = (2 / (n*(n-1))) * sum_{i<j} (E_ii + E_jj - 2*E_ij), so:
  #   d(mean_R)/d(E_ii)  =  2/n        (each diagonal enters n-1 pairs)
  #   d(mean_R)/d(E_ij)  = -4/(n*(n-1))  (each off-diagonal enters one pair)
  W      <- matrix(-4 / (n_focal * (n_focal - 1L)), n_focal, n_focal)
  diag(W) <- 2 / n_focal

  # Pre-compute the fixed RHS matrix (does not change with conductance).
  Zn <- .graph_rhs(graph_data, N)

  # Reuse the Cholesky symbolic factorization across evaluation points:
  # only the numeric values change between iterations, not the sparsity pattern.
  solver_reuse_state <- NULL

  for (i in seq_along(x_seq))
  {
    # Set the focal covariate to x_seq[i] across all raster cells; keep all
    # other covariates at their observed values.  Append the original rows so
    # that model.matrix stays full-rank for I()-wrapped or interacted terms.
    eval_data        <- x_data
    eval_data[[covariate]] <- x_seq[i]
    eval_data        <- rbind(eval_data, x_data)
    keep             <- seq_len(N)

    cond_fn   <- conductance_model_factory(formula, eval_data)
    cond_vals <- cond_fn(theta)

    conductance    <- cond_vals$conductance[keep]
    df__dtheta_mat <- .conductance_df_dtheta_matrix(cond_vals, theta)[keep, , drop = FALSE]

    # Solve the reduced Laplacian for the current conductance surface,
    # reusing the symbolic Cholesky factorization from the previous iteration.
    solver_state <- .terradish_solver_setup(
      graph_data, conductance,
      solver             = "direct",
      solver_reuse_state = solver_reuse_state
    )
    solve_result <- .terradish_solver_solve(solver_state, Zn)
    G  <- as.matrix(solve_result$solution)   # (N-1) x n_focal
    tG <- t(G)                               # n_focal x (N-1)

    # Carry the Cholesky factor forward: update() reuses the symbolic
    # factorization so only the numeric refactorization is repeated.
    solver_reuse_state <- list(
      type      = "direct",
      factor    = solver_state$factor,
      signature = solver_state$signature
    )

    # Genuine effective resistance distances among focal populations.
    E_eval <- graph_rhs_crossprod(graph_data$demes, N, G)  # n_focal x n_focal
    R_eval <- dist_from_cov(as.matrix(E_eval))             # n_focal x n_focal
    mean_R <- mean(R_eval[lower.tri(R_eval)])

    # Fitted response on the observed genetic-distance scale.
    estimates[i] <- response_components$offset +
      response_components$beta * mean_R

    # Gradient of mean_R w.r.t. theta via the adjoint (backpropagation) method.
    # This mirrors exactly what terradish_algorithm does for dl/d(theta), but
    # substituting W (the gradient of mean_R w.r.t. E) in place of the
    # measurement-model gradient dl/dE, no additional Laplacian solves needed.
    W_dQnG <- W %*% tG
    dl_dC  <- backpropagate_laplacian_to_conductance(W_dQnG, tG, graph_data$adj)
    grad_mean_R_theta <- c(crossprod(df__dtheta_mat, c(dl_dC)))

    # Delta-method variance: theta uncertainty propagated through beta * mean_R,
    # plus phi (intercept/slope/precision) uncertainty, plus residual variance.
    grad_phi         <- response_components$grad_template
    grad_phi["beta"] <- grad_phi["beta"] + mean_R

    var_theta <- response_components$beta^2 *
      max(drop(t(grad_mean_R_theta) %*% vcov_theta %*% grad_mean_R_theta), 0)
    var_phi   <- max(drop(t(grad_phi) %*% response_components$vcov_phi %*%
                            grad_phi), 0)
    pred_se   <- sqrt(var_theta + var_phi +
                      max(response_components$residual_var, 0))

    lower[i] <- estimates[i] - z * pred_se
    upper[i] <- estimates[i] + z * pred_se
  }

  data.frame(est = estimates, lower = pmin(lower, upper), upper = pmax(lower, upper))
}


# Marginal-association plots
.plot_terradish_marginal <- function(fit, data, covariates,
                                      conductance_model_factory, quantile, n,
                                      response_scale = FALSE,
                                      marginal_covariates = NULL,
                                      support = c("none", "focal"),
                                      support_probs = c(0, 1),
                                      clamp_covariates = NULL)
{
  support <- match.arg(support)

  if (is.null(data) || !inherits(data, c("terradish_graph", "radish_graph")))
    stop('Marginal plots require `data`: ',
         'supply the terradish_graph used for fitting.',
         call. = FALSE)

  if (.no_structure_boundary(fit$fit) || is.null(fit$mle$theta))
    stop("Cannot plot marginal associations: no conductance parameters estimated ",
         "(IBD or boundary model).",
         call. = FALSE)

  gaussian_plot_context <- attr(fit$submodels$f_internal,
                                "gaussian_scale_plot_context",
                                exact = TRUE)
  if (!is.null(gaussian_plot_context))
  {
    response_components <- if (isTRUE(response_scale))
      .marginal_response_components(fit)
    else
      NULL
    support_rows <- if (identical(support, "focal"))
      .support_rows(data, support = "focal")
    else
      NULL

    marginal_data <- .gaussian_scale_marginal_data(
      theta = fit$mle$theta_internal,
      vcov = .safe_hessian_inverse(fit$fit$hessian_internal),
      quantile = quantile,
      n = n,
      plot_context = gaussian_plot_context,
      response_components = response_components,
      graph_data = if (isTRUE(response_scale)) data else NULL,
      marginal_covariates = marginal_covariates,
      support_rows = support_rows,
      support_probs = support_probs,
      clamp_vars = clamp_covariates
    )

    ylab <- if (isTRUE(response_scale))
      if (.fit_uses_covariance_response(fit))
        "Predicted genetic covariance"
      else
        "Predicted genetic distance"
    else
      "Conductance"

    plot_levels <- levels(marginal_data$curve_data$covariate)
    plots <- lapply(plot_levels, function(panel_name) {
      curve_i <- marginal_data$curve_data[marginal_data$curve_data$covariate == panel_name,
                                          , drop = FALSE]
      rug_i <- marginal_data$rug_data[marginal_data$rug_data$covariate == panel_name,
                                      , drop = FALSE]
      ggplot(curve_i, aes(x = x, y = est)) +
        geom_ribbon(aes(ymin = lower, ymax = upper),
                    fill = "grey80", alpha = 0.5) +
        geom_line(linewidth = 0.6, colour = "black") +
        geom_rug(data = rug_i, aes(x = x), inherit.aes = FALSE,
                 sides = "b", linewidth = 0.3) +
        scale_x_continuous(labels = .terradish_plot_number) +
        scale_y_continuous(labels = .terradish_plot_number) +
        labs(title = panel_name, x = NULL, y = ylab) +  # labs() so users can override y
        .terradish_plot_theme()
    })
    names(plots) <- plot_levels
    return(.finalize_panel_plots(plots))
  }

  if (!inherits(conductance_model_factory,
                c("terradish_conductance_model_factory",
                  "radish_conductance_model_factory")))
    stop("`conductance_model` must be a conductance model factory ",
         "(e.g. loglinear_conductance).",
         call. = FALSE)
  if (isTRUE(attr(conductance_model_factory, "requires_fixed_graph", exact = TRUE)))
    stop("Marginal-association plots are not yet implemented for conductance models ",
         "that require the original raster graph during evaluation.",
         call. = FALSE)

  theta     <- coef(fit)
  formula   <- fit$formula

  # covariance matrix of theta (same calculation as summary.terradish)
  vcov_theta <- .safe_hessian_inverse(fit$fit$hessian)

  # raw variable names from the formula (not model-matrix column names)
  raw_vars <- all.vars(formula)

  # restrict to continuous covariates present in data$x
  available <- intersect(raw_vars, names(data$x))
  if (length(available) == 0)
    stop("No formula variables found in `data$x`.", call. = FALSE)

  is_cont <- vapply(data$x[, available, drop = FALSE], is.numeric, logical(1))
  if (any(!is_cont))
    warning("Skipping categorical covariates in marginal plots: ",
            paste(available[!is_cont], collapse = ", "),
            call. = FALSE)
  plot_vars <- available[is_cont]
  if (length(plot_vars) == 0)
    stop("No continuous covariates available to plot.", call. = FALSE)

  x_data_pre <- data$x[, available, drop = FALSE]
  back_transform_pre <- .marginal_back_transform(plot_vars, x_data_pre,
                                                 data$stack, covariates)
  plot_labels <- vapply(plot_vars, function(nm) {
    if (!is.null(back_transform_pre) && nm %in% names(back_transform_pre))
      back_transform_pre[[nm]]$label
    else
      paste0(nm, " (scaled)")
  }, character(1))
  plot_vars <- .select_marginal_covariates(marginal_covariates, plot_vars,
                                           labels = plot_labels)
  if (is.null(clamp_covariates))
    clamp_covariates <- plot_vars
  data <- .clamp_graph_covariates(
    data = data,
    support = support,
    support_probs = support_probs,
    clamp_covariates = clamp_covariates
  )

  # Average over the observed values of non-focal covariates so marginal
  # uncertainty reflects the empirical surface, not a single mean-covariate row.
  x_data <- data$x[, available, drop = FALSE]
  response_components <- if (isTRUE(response_scale))
    .marginal_response_components(fit)
  else
    NULL
  back_transform <- .marginal_back_transform(plot_vars, x_data,
                                             data$stack, covariates)

  curves <- vector("list", length(plot_vars))
  rugs <- vector("list", length(plot_vars))
  names(curves) <- names(rugs) <- plot_vars

  for (nm in plot_vars)
  {
    x_range <- range(x_data[[nm]])
    x_seq   <- seq(x_range[1], x_range[2], length.out = n)

    curve_i <- if (isTRUE(response_scale))
      .marginal_response_summary(
        formula = formula,
        x_data = x_data,
        x_seq = x_seq,
        covariate = nm,
        conductance_model_factory = conductance_model_factory,
        theta = theta,
        vcov_theta = vcov_theta,
        response_components = response_components,
        quantile = quantile,
        graph_data = data
      )
    else
      .marginal_effect_summary(
        formula = formula,
        x_data = x_data,
        x_seq = x_seq,
        covariate = nm,
        conductance_model_factory = conductance_model_factory,
        theta = theta,
        vcov_theta = vcov_theta,
        quantile = quantile
      )

    # x-axis: original scale if back-transform available
    if (!is.null(back_transform) && nm %in% names(back_transform))
    {
      bt       <- back_transform[[nm]]
      x_plot   <- bt$intercept + bt$slope * x_seq
      rug_vals <- bt$rug
      panel_lab <- bt$label
    } else {
      x_plot   <- x_seq
      rug_vals <- x_data[[nm]]
      panel_lab <- paste0(nm, " (scaled)")
    }

    x_order <- order(x_plot)
    x_plot <- x_plot[x_order]
    curve_i <- curve_i[x_order, , drop = FALSE]

    curves[[nm]] <- data.frame(covariate = panel_lab,
                               x = x_plot,
                               est = curve_i$est,
                               lower = curve_i$lower,
                               upper = curve_i$upper)
    rugs[[nm]] <- data.frame(covariate = panel_lab, x = rug_vals)
  }

  ylab <- if (isTRUE(response_scale))
    if (.fit_uses_covariance_response(fit))
      "Predicted genetic covariance"
    else
      "Predicted genetic distance"
  else
    "Conductance"
  panel_labels <- vapply(curves, function(z) z$covariate[1], character(1))
  plots <- lapply(seq_along(curves), function(i) {
    curve_i <- curves[[i]]
    rug_i <- rugs[[i]]
    panel_name <- panel_labels[i]

    ggplot(curve_i, aes(x = x, y = est)) +
      geom_ribbon(aes(ymin = lower, ymax = upper),
                  fill = "grey80", alpha = 0.5) +
      geom_line(linewidth = 0.6, colour = "black") +
      geom_rug(data = rug_i, aes(x = x), inherit.aes = FALSE,
               sides = "b", linewidth = 0.3) +
      scale_x_continuous(labels = .terradish_plot_number) +
      scale_y_continuous(labels = .terradish_plot_number) +
      labs(title = panel_name, x = NULL, y = ylab) +  # labs() so users can override y
      .terradish_plot_theme()
  })
  names(plots) <- panel_labels
  .finalize_panel_plots(plots)
}
