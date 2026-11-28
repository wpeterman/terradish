#' Plot a fitted model: fit, surface, marginal curves, and smoothing kernels
#'
#' Six plot types for objects returned by \code{\link{terradish}}. The
#' default type, \code{"marginal_response"}, and the \code{"surface"} and
#' \code{"marginal"} types need the graph, so call
#' \code{plot(fit, data = surface)}. \code{plot(fit)} alone, with neither
#' \code{type} nor \code{data}, shows the \code{"fit"} plot instead and says
#' so in a message. A type that needs the graph and is requested explicitly
#' without \code{data} stops with an error. The \code{"fit"},
#' \code{"resistance"}, and \code{"sigma"} types work without \code{data}.
#' \describe{
#'   \item{\code{"fit"}}{Observed against fitted genetic response on the scale
#'     the measurement model fits: genetic distances, squared distances for
#'     \code{\link{generalized_wishart}}, or covariances for
#'     \code{\link{wishart_covariance}}. The blue line marks equality.
#'     Covariance plots center both site dimensions by default (see
#'     \code{covariance_view}).}
#'   \item{\code{"resistance"}}{Observed genetic distance against fitted
#'     resistance distance for a distance-response model, with a
#'     least-squares line. It shows how closely the response follows the
#'     resistance geometry implied by the fitted conductance.}
#'   \item{\code{"surface"}}{Fitted conductance surface with pointwise
#'     confidence limits, displayed in three side-by-side panels. When Wald
#'     uncertainty is unavailable, the estimate is drawn and the plot's
#'     \code{status} attribute gives the reason the limits are missing.}
#'   \item{\code{"marginal"}}{Marginal association of each raster covariate
#'     with conductance. One covariate varies over its range, or across its
#'     levels for a categorical layer, while the others keep their observed
#'     values in every cell. For log-link models, log conductance is averaged
#'     over cells and exponentiated, giving the geometric mean conductance.
#'     The pointwise confidence band (95\% by default; see \code{quantile})
#'     comes from the delta method. Spline panels from
#'     \code{\link{smooth_loglinear_conductance}} are shown against the
#'     original covariate named inside each \code{s()} term rather than the
#'     basis columns. Gaussian scale-aware curves are conditional on the
#'     fitted \code{sigma} values and are shown on the smoothed covariate
#'     scale.}
#'   \item{\code{"marginal_response"}}{The fitted mean genetic response after
#'     setting one covariate to a common value in every cell, averaged over
#'     the modeled pairs or covariance entries. The mean uses the fitted
#'     measurement coefficients and any environmental terms. The bands
#'     describe uncertainty in that mean, not the spread of individual
#'     observations. Gaussian curves hold the smoothing scales fixed. In a
#'     model with a single covariate, conductance becomes uniform, so the
#'     curve is the \code{"marginal"} conductance curve inverted and rescaled.
#'     The plot is most informative when other covariates still vary across
#'     the landscape.}
#'   \item{\code{"sigma"}}{For Gaussian scale-aware conductance models, the
#'     fitted Gaussian kernel against distance for each \code{sigma} term,
#'     with a dashed line at the distance containing 90\% of the
#'     one-dimensional kernel mass and a shaded confidence interval for that
#'     distance when one is available. The label names the interval as a
#'     profile interval, stored by \code{\link{gaussian_scale_profile}} at the
#'     same level, or a Wald interval. These distances summarize the smoothing
#'     kernel and are not movement or dispersal distances.}
#' }
#'
#' For \code{type = "surface"}, \code{"marginal"}, and
#' \code{"marginal_response"}, optional support-constrained evaluation can be
#' requested with \code{support = "focal"} to clamp selected covariates to
#' empirical focal-site support before prediction.
#'
#' @param x A fitted \code{terradish} object.
#' @param type Plot type, one of the six described above. The default is
#'   \code{"marginal_response"} when \code{data} is supplied and
#'   \code{"fit"} otherwise.
#' @param data The \code{terradish_graph} used when fitting \code{x}.
#'   Required for \code{"surface"}, \code{"marginal"}, and
#'   \code{"marginal_response"}. Surface plots and log-linear or spline
#'   \code{"marginal"} plots also accept a prediction graph, built by
#'   \code{\link{conductance_surface}} from new rasters with the same layers,
#'   to map or summarize the fitted model on another landscape.
#'   Marginal-response plots and Gaussian marginal plots need the fitted graph.
#' @param covariance_view For covariance-response fit and marginal-response
#'   plots, \code{"contrast"} (default) centers both site dimensions.
#'   \code{"full"} uses the full fitted and observed covariance entries.
#' @param covariates Optional \code{SpatRaster} of covariates on their
#'   \strong{original (unscaled)} scale. When supplied for
#'   \code{type = "marginal"}, the x-axis of each panel is back-transformed to
#'   the original units using the corresponding per-layer offset and divisor.
#'   Layer names must match the covariate names used in the model formula.
#'   Gaussian scale-aware fits ignore \code{covariates}, with a warning, and
#'   label their axes from the scaling stored with the fitted rasters.
#' @param marginal_covariates Optional character vector used with
#'   \code{type = "marginal"} or \code{type = "marginal_response"} to plot only
#'   selected covariate panels. Values should usually be raw formula variable
#'   names such as \code{"altitude"}; displayed panel labels are also accepted.
#' @param conductance_model Optional conductance model factory used when fitting
#'   \code{x}. When omitted, \code{plot()} first tries to reuse the fitted
#'   factory and fitted design in \code{x}, and supplying that same factory
#'   gives the same result. A different factory is evaluated on the plotting
#'   values, so any transformation it computes from the data, such as
#'   standardizing a layer, is recomputed there. Gaussian plots use the stored
#'   smoothed covariate context.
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
#' @param ... For \code{type = "fit"} or \code{"resistance"}, the base-style arguments
#'   \code{xlab}, \code{ylab}, \code{main}, \code{pch}, \code{cex}, and
#'   \code{col}; anything else is passed to the point layer
#'   (\code{ggplot2::geom_point()}). Ignored for the other types.
#'
#' @return
#' A plot object that is returned visibly so base R auto-printing works as
#' expected:
#' \itemize{
#'   \item \code{"fit"} and \code{"resistance"}: a \code{ggplot} object with
#'     one point per site pair, plus each site's variance for covariance
#'     responses.
#'   \item \code{"surface"}, \code{"marginal"}, \code{"marginal_response"},
#'     and \code{"sigma"}: either a single \code{ggplot} object (one panel) or
#'     a named list of \code{ggplot} objects (multiple panels), with one plot
#'     per panel or covariate. A \code{status} attribute explains missing
#'     intervals or diagnostic curvature when available.
#' }
#' @details Fit and resistance plots need the observed response, and surface
#'   and marginal plots need the fitted model closures.
#'   \code{\link{slim_terradish}} removes the closures by default and the
#'   response on request, and the sigma plot still works on slim fits. When a
#'   plot needs a component that slimming removed, or the fit or graph cannot
#'   support it (a sigma plot of a model without Gaussian scales, or a
#'   marginal-response or Gaussian plot on a graph other than the fitted one),
#'   it stops with a condition of class \code{terradish_unavailable},
#'   described in \code{\link{slim_terradish}}. Argument errors, such as a
#'   missing \code{data}, are ordinary errors.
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
#' # associations with intervals for the mean response.
#' plot(fit, data = surface)
#'
#' # Observed and fitted genetic distances on the measurement-model scale.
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
                                     "marginal", "sigma", "resistance"),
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
                            covariance_view = c("contrast", "full"),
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
  covariance_view <- match.arg(covariance_view)
  if (type %in% c("surface", "marginal", "marginal_response", "sigma"))
    .confidence_level(quantile, "quantile")
  if (type %in% c("marginal", "marginal_response"))
  {
    .terradish_require_submodels(x, paste0("plot(type = '", type, "')"))
    conductance_model <- .resolve_plot_conductance_model(x, conductance_model)
  }
  if (is.null(n)) n <- if (type == "marginal_response") 100L else 200L
  if (type %in% c("marginal", "marginal_response", "sigma") &&
      (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 2 ||
       n > .Machine$integer.max || n != as.integer(n)))
    stop("n must be an integer of at least two plot evaluation points.", call. = FALSE)
  out <- switch(type,
                fit      = .plot_terradish_fit(x, covariance_view = covariance_view, ...),
                resistance = .plot_terradish_fit(x, resistance = TRUE, ...),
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
                                                             covariance_view = covariance_view,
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
  # The factory used for fitting gives the same curve as the default route,
  # which reuses the fitted design instead of refitting transforms such as
  # scale() on the plotting rows.
  if (!is.null(conductance_model) && !is.null(fit$submodels$f_factory) &&
      identical(conductance_model, fit$submodels$f_factory))
    conductance_model <- NULL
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

  factory <- fit$submodels$f_factory
  if (identical(factory, loglinear_conductance))
  {
    reference <- fitted_model
    factory <- function(formula, x) .loglinear_prediction_model(reference, x)
    class(factory) <- class(loglinear_conductance)
    attr(factory, "link") <- "log"
  }
  if (!is.function(factory))
    .terradish_unavailable("Marginal plotting", "missing_design",
      "Marginal plotting requires a retained conductance model factory.")
  factory
}

.conductance_factory_uses_log_link <- function(conductance_model_factory)
{
  identical(conductance_model_factory, loglinear_conductance) ||
    identical(conductance_model_factory, smooth_loglinear_conductance) ||
    identical(attr(conductance_model_factory, "link", exact = TRUE), "log")
}

.fit_uses_covariance_response <- function(fit)
{
  identical(.terradish_fit_comparison_contract(fit)$likelihood_family,
            "wishart_covariance")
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

  # By default clamp numeric layers only, as documented; factor levels have no
  # range to clamp, so warn only when a user names one.
  if (is.null(clamp_covariates))
    clamp_covariates <- names(out$x)[vapply(out$x, is.numeric, logical(1))]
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
  if (is.null(fit$gaussian_scale_info) &&
      is.null(attr(fit$submodels$f, "gaussian_scale_info", exact = TRUE)))
    .terradish_unavailable("Sigma plotting", "not_gaussian",
      "The sigma plot needs a fit from gaussian_smoothed_loglinear_conductance().")
  sigma_table <- gaussian_scale_summary(fit, distance_per_map_unit = distance_per_map_unit,
                                       distance_unit = distance_unit)
  sigma_names <- paste0("sigma.", sigma_table$covariate)
  ci <- confint.terradish(fit, parm = sigma_names, level = quantile)
  status <- attr(ci, "status", exact = TRUE)
  sigma_lower <- ci[, 1L]
  sigma_upper <- ci[, 2L]
  # confint() uses a stored profile interval when its level matches, so say
  # which kind each panel shows and keep the exact level, such as 92.5%.
  profiled <- vapply(as.character(sigma_table$covariate), function(layer) {
    profile <- fit$scale_profiles[[layer]]
    !is.null(profile) && isTRUE(all.equal(profile$level, quantile))
  }, logical(1))
  interval_kind <- ifelse(profiled, "profile", "Wald")
  level_text <- format(100 * quantile, digits = 10L, trim = TRUE, scientific = FALSE)

  kernel_mass <- 0.9
  z_mass <- qnorm((1 + kernel_mass) / 2)
  distance_scale <- if (is.null(distance_per_map_unit)) 1 else distance_per_map_unit
  distance_label <- if (!is.null(distance_per_map_unit))
    if (is.null(distance_unit)) "converted units" else distance_unit
  else if (all(sigma_table$native_unit == "degrees")) "degrees" else "map units"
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
    "sigma = %.2f %s\neffective 90%% = %.2f %s\n%s%% %s CI: [%.2f, %.2f] %s",
    summary_data$sigma, distance_label,
    summary_data$distance, distance_label,
    level_text, interval_kind,
    summary_data$distance_lower, summary_data$distance_upper,
    distance_label
  )

  plots <- lapply(seq_len(nrow(summary_data)), function(i) {
    covariate_i <- summary_data$covariate[i]
    curve_i <- curve_data[curve_data$covariate == covariate_i, , drop = FALSE]
    summary_i <- summary_data[i, , drop = FALSE]
    band <- summary_i[is.finite(summary_i$distance_lower) &
                      is.finite(summary_i$distance_upper), , drop = FALSE]

    ggplot(curve_i, aes(x = distance, y = weight)) +
      geom_rect(data = band,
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
           y = "Weight", subtitle = if (!is.null(status)) status$reason) +
      .terradish_plot_theme()
  })
  names(plots) <- summary_data$covariate
  out <- .finalize_panel_plots(plots)
  attr(out, "status") <- status
  out
}


# ---- internal helpers -------------------------------------------------------

# Observed vs. fitted plot
.center_response <- function(S)
{
  center <- rowMeans(S)
  S - outer(center, center, "+") + mean(center)
}

.plot_terradish_fit <- function(fit, xlab = NULL, ylab = NULL, main = "",
                                 pch = 19, cex = 0.6, col = "#00000099",
                                 resistance = FALSE, covariance_view = "contrast", ...)
{
  obs <- .terradish_require_response(fit, "Fit plotting")
  family <- .terradish_fit_comparison_contract(fit)$likelihood_family
  if (is.null(family))
    .terradish_unavailable("Fit plotting", "unknown_measurement_family",
      "The fit does not identify the scale of its observed response.")
  covariance <- identical(family, "wishart_covariance")
  if (resistance && covariance)
    .terradish_unavailable("Resistance diagnostic", "covariance_response",
      "The resistance diagnostic uses distance responses. Use type = 'fit' for covariance.")
  pred <- fitted(fit, if (resistance) "distance" else "response")
  if (covariance && covariance_view == "contrast")
  {
    obs <- .center_response(obs)
    pred <- .center_response(pred)
  }
  label <- switch(family,
    wishart_covariance = if (covariance_view == "contrast") "Genetic contrast covariance" else "Genetic covariance",
    generalized_wishart_distance = "Squared genetic distance",
    "Genetic distance")
  if (is.null(xlab)) xlab <- if (resistance) "Resistance distance (fitted)" else paste(label, "(fitted)")
  if (is.null(ylab)) ylab <- paste(label, "(observed)")
  keep <- lower.tri(obs, diag = covariance)
  plot_data <- data.frame(observed = obs[keep], fitted = pred[keep])
  line <- if (resistance && isTRUE(stats::sd(plot_data$fitted) > 0))
    coef(lm(observed ~ fitted, data = plot_data)) else if (!resistance) c(0, 1)
  out <- ggplot(plot_data, aes(x = fitted, y = observed)) +
    geom_point(colour = col, shape = pch, size = 1.5 * cex, ...) +
    scale_x_continuous(labels = .terradish_plot_number) +
    scale_y_continuous(labels = .terradish_plot_number) +
    labs(x = xlab, y = ylab, title = main) +
    .terradish_plot_theme()
  if (length(line) == 2L && all(is.finite(line)))
    out <- out + geom_abline(intercept = unname(line[1L]), slope = unname(line[2L]),
                             colour = "steelblue", linewidth = 0.8)
  out
}

.plot_terradish_surface <- function(fit, data, quantile,
                                    support = c("none", "focal"),
                                    support_probs = c(0, 1),
                                    clamp_covariates = NULL)
{
  if (is.null(data) || !inherits(data, c("terradish_graph", "radish_graph")))
    .terradish_unavailable("Surface plotting", "missing_graph",
      "Surface plotting requires `data`, the fitted or prediction graph.")

  cond <- conductance(data, fit, quantile = quantile, support = support,
                      support_probs = support_probs, clamp_covariates = clamp_covariates)
  status <- attr(cond, "status", exact = TRUE)
  if (inherits(cond, "SpatRaster"))
    tab <- as.data.frame(cond, xy = TRUE, na.rm = NA)
  else
  {
    xy <- data$vertex_coordinates
    if (is.null(xy) || nrow(xy) != nrow(cond))
      .terradish_unavailable("Surface plotting", "missing_geometry",
        "Surface plotting requires the raster stack or retained vertex coordinates.")
    tab <- data.frame(x = xy[, 1L], y = xy[, 2L], cond, check.names = FALSE)
  }

  channels <- 3:5
  has_ci <- any(is.finite(tab[[4L]]) & is.finite(tab[[5L]]))
  if (!has_ci) channels <- channels[1L]
  pct <- format(100 * quantile, digits = 10L, trim = TRUE, scientific = FALSE)
  panel_names <- c("Fitted conductance", paste0("Lower ", pct, "% CI"),
                   paste0("Upper ", pct, "% CI"))[seq_along(channels)]
  clim <- range(unlist(tab[channels]), finite = TRUE)
  panels <- lapply(seq_along(channels), function(i) {
    plotted <- data.frame(x = tab$x, y = tab$y, conductance = tab[[channels[i]]])
    plotted <- plotted[is.finite(plotted$conductance), , drop = FALSE]
    ggplot(plotted, aes(x = x, y = y, fill = conductance)) +
      geom_raster() + coord_equal(expand = FALSE) +
      scale_fill_gradientn(colours = terrain.colors(100), limits = clim,
                           name = "Conductance") +
      scale_x_continuous(labels = .terradish_plot_number) +
      scale_y_continuous(labels = .terradish_plot_number) +
      labs(title = panel_names[i], x = NULL, y = NULL,
           subtitle = if (!is.null(status)) status$reason) +
      .terradish_plot_theme()
  })
  names(panels) <- panel_names
  out <- .finalize_panel_plots(panels)
  attr(out, "status") <- status
  out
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

  # The original units come from matching cells of the saved stack.
  if (is.null(data_stack))
  {
    warning("Cannot recover original units because the graph has no saved raster stack. ",
            "Build it with conductance_surface(..., saveStack = TRUE).", call. = FALSE)
    return(NULL)
  }
  out <- list()
  for (nm in matched)
  {
    if (!nm %in% names(data_stack) ||
        !isTRUE(terra::compareGeom(data_stack[[nm]], covariates[[nm]], stopOnError = FALSE)))
    {
      warning("Cannot recover original units for '", nm,
              "' because the raster geometry could not be matched.", call. = FALSE)
      next
    }
    scaled <- values(data_stack[[nm]], dataframe = FALSE)[, 1L]
    original <- values(covariates[[nm]], dataframe = FALSE)[, 1L]
    keep <- is.finite(scaled) & is.finite(original)
    if (sum(keep) < 2L || sd(scaled[keep]) <= 0)
    {
      warning("Cannot recover original units for '", nm, "' from a constant or missing layer.",
              call. = FALSE)
      next
    }
    mapping <- lm(original[keep] ~ scaled[keep])
    if (max(abs(residuals(mapping))) > sqrt(.Machine$double.eps) * max(1, abs(original[keep])) ||
        coef(mapping)[2L] <= 0)
    {
      warning("The supplied original layer '", nm,
              "' does not reproduce the fitted linear scaling.", call. = FALSE)
      next
    }
    intercept <- unname(coef(mapping)[1L])
    slope <- unname(coef(mapping)[2L])
    out[[nm]] <- list(intercept = intercept, slope = slope, label = paste0(nm, " (original scale)"),
                      rug = intercept + slope * x_data[[nm]])
  }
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
    eval_data[[covariate]] <- if (is.factor(x_data[[covariate]]))
      factor(rep(x_seq[i], nrow(eval_data)), levels = levels(x_data[[covariate]]))
    else x_seq[i]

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
      se_i <- sqrt(.marginal_variance(grad_i, vcov_theta))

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
      se_i <- sqrt(.marginal_variance(grad_i, vcov_theta))

      lower[i] <- max(estimates[i] - z * se_i, 0)
      upper[i] <- estimates[i] + z * se_i
    }
  }

  data.frame(est = estimates, lower = pmin(lower, upper), upper = pmax(lower, upper))
}

.marginal_variance <- function(gradient, covariance)
{
  active <- which(gradient != 0)
  if (!length(active)) return(0)
  V <- covariance[active, active, drop = FALSE]
  if (any(!is.finite(V))) return(NA_real_)
  value <- as.numeric(crossprod(gradient[active], V %*% gradient[active]))
  if (is.finite(value) && value >= 0) value else NA_real_
}

.marginal_response_components <- function(fit, covariance_view = "contrast",
                                          theta_scale = "external")
{
  family <- .terradish_fit_comparison_contract(fit)$likelihood_family
  if (is.null(family))
    .terradish_unavailable("Marginal response", "unknown_measurement_family",
      "Marginal response requires a known built-in measurement family.")
  phi <- fit$fit$phi[, 1L]
  n <- nobs.terradish(fit)
  offset_gradient <- setNames(numeric(length(phi)), names(phi))
  slope <- if (family == "gaussian_distance") "beta" else "tau"
  if (!slope %in% names(phi))
    .terradish_unavailable("Marginal response", "missing_nuisance",
      "Marginal response requires the fitted measurement slope.")

  # A symmetric weight matrix averages each modeled pair once.
  if (family == "wishart_covariance")
  {
    n_entries <- n * (n + 1) / 2
    W <- matrix(1 / (2 * n_entries), n, n)
    diag(W) <- 1 / n_entries
    if (covariance_view == "contrast") W <- .center_response(W)
  }
  else
  {
    W <- matrix(-2 / (n * (n - 1)), n, n)
    diag(W) <- 2 / n
  }

  if (family == "gaussian_distance")
  {
    offset_gradient["alpha"] <- 1
    columns <- fit$comparison$measurement_columns
    if (!is.null(columns)) offset_gradient[colnames(columns)] <- colMeans(columns)
    offset <- sum(phi * offset_gradient)
  }
  else
  {
    kernels <- attr(fit$submodels$g, "kernel_covariates", exact = TRUE)
    if (!is.null(kernels))
    {
      weights <- vapply(seq_len(dim(kernels)[3L]), function(i) sum(W * kernels[, , i]), numeric(1))
      kernel_names <- dimnames(kernels)[[3L]]
      if (is.null(kernel_names)) kernel_names <- paste0("kernel_", seq_along(weights))
      offset_gradient[paste0("lambda_", sub("^kernel_", "", kernel_names))] <- weights
    }
    offset <- sum(phi * offset_gradient)
    nugget <- exp(phi[["sigma"]]) * sum(diag(W))
    offset <- offset + nugget
    offset_gradient["sigma"] <- nugget
  }

  # Parameters held at a boundary have no Wald variance; treat them as fixed
  # so the band reflects the remaining parameters.
  omitted <- .nuisance_omitted(fit)
  offset_gradient[intersect(names(offset_gradient), omitted)] <- 0
  V <- .information_covariance(fit$fit$phi_hessian, names(phi), omit = omitted)
  sensitivity <- fit$fit$phi_sensitivity
  if (!is.null(sensitivity) && theta_scale == "external")
    sensitivity <- sweep(sensitivity, 2L,
      .conductance_model_parameter_scale(fit$submodels$f_internal), "/")
  list(W = W, offset = offset, slope = unname(phi[[slope]]),
       slope_name = slope, offset_gradient = offset_gradient,
       vcov = V, sensitivity = sensitivity,
       solver = if (is.null(fit$fit_settings$solver)) "direct" else fit$fit_settings$solver,
       solver_control = fit$fit_settings$solver_control)
}

.marginal_response_point <- function(conductance, derivative, graph, rhs,
                                     components, vcov, z, reuse)
{
  solver <- .terradish_solver_setup(graph, conductance, solver = components$solver,
    solver_control = components$solver_control, solver_reuse_state = reuse)
  solved <- .terradish_solver_solve(solver, rhs)
  G <- as.matrix(solved$solution)
  E <- graph_rhs_crossprod(graph$demes, length(conductance), G)
  W <- components$W
  quantity <- sum(W * E)
  estimate <- components$offset + components$slope * quantity
  derivative_phi <- components$offset_gradient
  derivative_phi[components$slope_name] <- quantity
  derivative_theta <- components$slope * c(crossprod(derivative, c(
    backpropagate_laplacian_to_conductance(W %*% t(G), t(G), graph$adj))))
  # The profiled nuisance parameters move with conductance. Gaussian plots
  # use the beta columns of this derivative while holding the scales fixed.
  if (!is.null(components$sensitivity))
  {
    columns <- match(colnames(vcov), colnames(components$sensitivity))
    J <- components$sensitivity
    if (length(columns) == length(derivative_theta) && !anyNA(columns))
      derivative_theta <- derivative_theta + c(derivative_phi %*% J[, columns, drop = FALSE])
  }
  se <- sqrt(.marginal_variance(derivative_theta, vcov) +
             .marginal_variance(derivative_phi, components$vcov))
  reuse <- if (identical(solver$type, "direct"))
    list(type = "direct", factor = solver$factor, handle = solver$handle,
         signature = solver$signature)
  list(est = estimate, lower = estimate - z * se, upper = estimate + z * se,
       reuse = reuse)
}

.marginal_response_summary <- function(formula, x_data, x_seq, covariate,
                                       conductance_model_factory, theta,
                                       vcov_theta, response_components,
                                       quantile, graph_data)
{
  z <- qnorm((1 + quantile) / 2)
  N <- nrow(x_data)
  rhs <- .graph_rhs(graph_data, N)
  estimates <- lower <- upper <- numeric(length(x_seq))
  reuse <- NULL
  for (i in seq_along(x_seq))
  {
    updated <- x_data
    updated[[covariate]] <- if (is.factor(x_data[[covariate]]))
      factor(rep(x_seq[i], N), levels = levels(x_data[[covariate]]))
    else x_seq[i]
    cond <- conductance_model_factory(formula, rbind(updated, x_data))(theta)
    keep <- seq_len(N)
    point <- .marginal_response_point(
      cond$conductance[keep],
      .conductance_df_dtheta_matrix(cond, theta)[keep, , drop = FALSE],
      graph_data, rhs, response_components, vcov_theta, z, reuse)
    estimates[i] <- point$est
    lower[i] <- point$lower
    upper[i] <- point$upper
    reuse <- point$reuse
  }
  data.frame(est = estimates, lower = lower, upper = upper)
}

# Marginal-association plots
.plot_terradish_marginal <- function(fit, data, covariates,
                                      conductance_model_factory, quantile, n,
                                      response_scale = FALSE,
                                      covariance_view = "contrast",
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
    .terradish_unavailable("Marginal plotting", "no_coefficients",
      "Marginal plots require estimated conductance coefficients. This fit is uniform or its conductance response is unidentified.")

  # The response mean averages over the fitted sites and covariate values, so
  # require the fitted graph itself, covariates included, when it is recorded.
  if (response_scale)
  {
    same_graph <- if (!is.null(fit$comparison$graph))
      identical(.graph_fingerprint(data), fit$comparison$graph)
    else if (!is.null(fit$comparison$graph_domain))
      identical(.graph_domain_fingerprint(data, sites = fit$fit$site_ids),
                fit$comparison$graph_domain)
    else TRUE
    if (!same_graph)
      .terradish_unavailable("Marginal response", "different_graph",
        "Marginal response needs the fitted graph, with the same cells, sampling sites, and covariate values.")
  }
  components <- if (response_scale) .marginal_response_components(fit, covariance_view,
    theta_scale = if (!is.null(fit$gaussian_scale_info)) "internal" else "external")
  # Response curves and their bands describe the mean over modeled entries.
  axis_label <- if (!response_scale) "Conductance" else if (components$slope_name == "beta")
    "Mean fitted genetic distance" else if (.fit_uses_covariance_response(fit))
    if (covariance_view == "contrast") "Mean fitted contrast covariance" else "Mean fitted genetic covariance"
  else "Mean fitted squared genetic distance"
  V <- .terradish_conductance_vcov(fit)
  plot_status <- attr(V, "status", exact = TRUE)
  if (is.null(plot_status) && !is.null(components))
    plot_status <- attr(components$vcov, "status", exact = TRUE)

  gaussian_plot_context <- attr(fit$submodels$f_internal,
                                "gaussian_scale_plot_context",
                                exact = TRUE)
  if (!is.null(gaussian_plot_context))
  {
    tryCatch(.validate_conductance_graph(fit$submodels$f_factory, data),
      error = function(e) .terradish_unavailable("Gaussian marginal plotting",
        "different_graph", conditionMessage(e)))
    # Gaussian axes come from the scaling stored with the fitted rasters.
    if (!is.null(covariates))
      warning("`covariates` is ignored for Gaussian scale-aware fits. Axes use the ",
              "scaling stored with the fitted rasters.", call. = FALSE)
    parameters <- names(fit$mle$theta_internal)
    internal_vcov <- .information_covariance(fit$fit$hessian_internal, parameters,
                                              omit = gaussian_plot_context$sigma_names)
    if (is.null(plot_status)) plot_status <- attr(internal_vcov, "status", exact = TRUE)
    support_rows <- if (identical(support, "focal"))
      .support_rows(data, support = "focal")
    else
      NULL

    marginal_data <- .gaussian_scale_marginal_data(
      theta = fit$mle$theta_internal,
      vcov = internal_vcov,
      quantile = quantile,
      n = n,
      plot_context = gaussian_plot_context,
      response_components = components,
      graph_data = if (isTRUE(response_scale)) data else NULL,
      marginal_covariates = marginal_covariates,
      support_rows = support_rows,
      support_probs = support_probs,
      clamp_vars = clamp_covariates
    )

    plot_levels <- levels(marginal_data$curve_data$covariate)
    plots <- lapply(plot_levels, function(panel_name) {
      curve_i <- marginal_data$curve_data[marginal_data$curve_data$covariate == panel_name,
                                          , drop = FALSE]
      rug_i <- marginal_data$rug_data[marginal_data$rug_data$covariate == panel_name,
                                      , drop = FALSE]
      ggplot(curve_i, aes(x = x, y = est)) +
        geom_ribbon(data = curve_i[is.finite(curve_i$lower) & is.finite(curve_i$upper), ],
                    aes(ymin = lower, ymax = upper), fill = "grey80", alpha = 0.5) +
        geom_line(linewidth = 0.6, colour = "black") +
        geom_rug(data = rug_i, aes(x = x), inherit.aes = FALSE,
                 sides = "b", linewidth = 0.3) +
        scale_x_continuous(labels = .terradish_plot_number) +
        scale_y_continuous(labels = .terradish_plot_number) +
        labs(title = panel_name, x = NULL, y = axis_label,
             subtitle = if (!is.null(plot_status)) plot_status$reason) +
        .terradish_plot_theme()
    })
    names(plots) <- plot_levels
    out <- .finalize_panel_plots(plots)
    attr(out, "status") <- plot_status
    return(out)
  }

  if (!inherits(conductance_model_factory,
                c("terradish_conductance_model_factory",
                  "radish_conductance_model_factory")))
    stop("`conductance_model` must be a conductance model factory ",
         "(e.g. loglinear_conductance).",
         call. = FALSE)
  if (isTRUE(attr(conductance_model_factory, "requires_fixed_graph", exact = TRUE)))
    .terradish_unavailable("Marginal plotting", "unsupported_factory",
      paste("Marginal plots are not implemented for conductance models that",
            "require the original raster graph during evaluation."))

  theta     <- coef(fit)
  formula   <- fit$formula

  vcov_theta <- V

  # raw variable names from the formula (not model-matrix column names)
  raw_vars <- all.vars(formula)

  available <- intersect(raw_vars, names(data$x))
  if (!length(available))
    .terradish_unavailable("Marginal plotting", "missing_predictors",
      "The graph lacks the fitted raster predictors.")
  plot_vars <- available
  numeric_vars <- plot_vars[vapply(data$x[, plot_vars, drop = FALSE], is.numeric, logical(1))]

  x_data_pre <- data$x[, available, drop = FALSE]
  back_transform_pre <- .marginal_back_transform(numeric_vars, x_data_pre,
                                                 data$stack, covariates)
  plot_labels <- vapply(plot_vars, function(nm) {
    if (!is.null(back_transform_pre) && nm %in% names(back_transform_pre))
      back_transform_pre[[nm]]$label
    else
      nm
  }, character(1))
  plot_vars <- .select_marginal_covariates(marginal_covariates, plot_vars,
                                           labels = plot_labels)
  if (is.null(clamp_covariates)) clamp_covariates <- intersect(plot_vars, numeric_vars)
  if (support == "focal" && !length(clamp_covariates))
    .terradish_unavailable("Marginal plotting", "categorical_clamp",
      "Focal support limits apply to numeric predictors. Plot categorical levels with support = 'none'.")
  data <- .clamp_graph_covariates(
    data = data,
    support = support,
    support_probs = support_probs,
    clamp_covariates = clamp_covariates
  )

  # Average over the observed values of non-focal covariates so marginal
  # uncertainty reflects the empirical surface, not a single mean-covariate row.
  x_data <- data$x[, available, drop = FALSE]
  back_transform <- back_transform_pre
  for (nm in names(back_transform))
    back_transform[[nm]]$rug <- back_transform[[nm]]$intercept +
      back_transform[[nm]]$slope * x_data[[nm]]
  if (!is.null(covariates) && any(!intersect(plot_vars, numeric_vars) %in% names(back_transform)))
  {
    reason <- "Some original raster units could not be verified. Those axes use the fitted input values."
    if (is.null(plot_status))
      plot_status <- list(code = "unverified_original_units", reason = reason)
    else
      plot_status$reason <- paste(plot_status$reason, reason)
  }

  curves <- vector("list", length(plot_vars))
  rugs <- vector("list", length(plot_vars))
  names(curves) <- names(rugs) <- plot_vars

  for (nm in plot_vars)
  {
    categorical <- is.factor(x_data[[nm]])
    x_seq <- if (categorical) levels(x_data[[nm]]) else
      seq(min(x_data[[nm]]), max(x_data[[nm]]), length.out = n)

    curve_i <- if (isTRUE(response_scale))
      .marginal_response_summary(
        formula = formula,
        x_data = x_data,
        x_seq = x_seq,
        covariate = nm,
        conductance_model_factory = conductance_model_factory,
        theta = theta,
        vcov_theta = vcov_theta,
        response_components = components,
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
      panel_lab <- nm
      if (categorical) x_plot <- factor(x_plot, levels = x_seq)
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

  if (is.null(plot_status) &&
      any(vapply(curves, function(z) any(!is.finite(z$lower) | !is.finite(z$upper)),
                 logical(1))))
    plot_status <- list(code = "band_unavailable",
      reason = "Uncertainty bands are unavailable at some covariate values.")
  panel_labels <- vapply(curves, function(z) z$covariate[1], character(1))
  plots <- lapply(seq_along(curves), function(i) {
    curve_i <- curves[[i]]
    rug_i <- rugs[[i]]
    panel_name <- panel_labels[i]

    panel <- ggplot(curve_i, aes(x = x, y = est)) +
      scale_y_continuous(labels = .terradish_plot_number) +
      labs(title = panel_name, x = NULL, y = axis_label,
           subtitle = if (!is.null(plot_status)) plot_status$reason) +
      .terradish_plot_theme()
    limits <- curve_i[is.finite(curve_i$lower) & is.finite(curve_i$upper), , drop = FALSE]
    if (is.factor(curve_i$x))
    {
      # A level with no uncertainty of its own, such as the reference level of
      # a single-factor model, gets a point without a zero-width bar.
      limits <- limits[limits$upper > limits$lower, , drop = FALSE]
      panel + geom_point() +
        ggplot2::geom_errorbar(data = limits, aes(ymin = lower, ymax = upper), width = .18)
    }
    else
      panel + geom_ribbon(data = limits, aes(ymin = lower, ymax = upper),
                          fill = "grey80", alpha = 0.5) +
        geom_line(linewidth = 0.6, colour = "black") +
        geom_rug(data = rug_i, aes(x = x), inherit.aes = FALSE,
                 sides = "b", linewidth = 0.3) +
        scale_x_continuous(labels = .terradish_plot_number)
  })
  names(plots) <- panel_labels
  out <- .finalize_panel_plots(plots)
  attr(out, "status") <- plot_status
  out
}
