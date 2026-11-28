.gaussian_scale_strip_identity <- function(expr)
{
  if (is.call(expr))
  {
    if (length(expr) == 2L && identical(expr[[1]], as.name("I")))
      return(.gaussian_scale_strip_identity(expr[[2]]))

    for (i in 2:length(expr))
      expr[[i]] <- .gaussian_scale_strip_identity(expr[[i]])
  }

  expr
}

.gaussian_scale_formula_expression <- function(label)
{
  expr_text <- gsub(":", "*", label, fixed = TRUE)
  expr <- tryCatch(str2lang(expr_text),
                   error = function(e)
                     stop("Could not parse Gaussian scale-aware term `", label, "`",
                          call. = FALSE))
  .gaussian_scale_strip_identity(expr)
}

.gaussian_scale_term_spec <- function(label, raw_vars)
{
  expr <- .gaussian_scale_formula_expression(label)

  first <- setNames(vector("list", length(raw_vars)), raw_vars)
  second <- setNames(vector("list", length(raw_vars)), raw_vars)

  for (v in raw_vars)
  {
    first[[v]] <- tryCatch(
      .gaussian_scale_strip_identity(D(expr, v)),
      error = function(e)
        stop("Gaussian scale-aware conductance does not support term `", label,
             "` because its derivative with respect to `", v,
             "` could not be constructed analytically.",
             call. = FALSE)
    )
    second[[v]] <- setNames(vector("list", length(raw_vars)), raw_vars)
  }

  for (v in raw_vars)
    for (w in raw_vars)
      second[[v]][[w]] <- tryCatch(
        .gaussian_scale_strip_identity(D(first[[v]], w)),
        error = function(e)
          stop("Gaussian scale-aware conductance does not support term `", label,
               "` because its second derivative with respect to `", v,
               "` and `", w, "` could not be constructed analytically.",
               call. = FALSE)
      )

  list(label = label, expr = expr, first = first, second = second)
}

.gaussian_scale_formula_spec <- function(formula, stack_names)
{
  stopifnot(inherits(formula, "formula"))

  tt <- terms(formula)
  raw_vars <- unique(all.vars(delete.response(tt)))
  term_labels <- attr(tt, "term.labels")

  if (!length(raw_vars))
    stop("Gaussian scale-aware conductance requires at least one raster covariate",
         call. = FALSE)
  if (!length(term_labels))
    stop("Gaussian scale-aware conductance requires at least one non-intercept raster term",
         call. = FALSE)
  if (!all(raw_vars %in% stack_names))
    stop("All formula variables must be present in the retained raster stack",
         call. = FALSE)

  list(
    raw_vars = raw_vars,
    term_labels = term_labels,
    term_specs = lapply(term_labels, .gaussian_scale_term_spec, raw_vars = raw_vars)
  )
}

.validate_gaussian_scale_vars <- function(scale_vars, vars)
{
  if (is.null(scale_vars))
    return(vars)

  scale_vars <- as.character(scale_vars)
  if (!all(scale_vars %in% vars))
    stop("`scale_vars` must be a subset of the raster variables used in the formula",
         call. = FALSE)

  unique(scale_vars)
}

.coerce_gaussian_scale_bound <- function(x, scale_vars, default, arg_name)
{
  if (!length(scale_vars))
    return(setNames(numeric(), character()))

  if (is.null(x))
    return(setNames(rep(default, length(scale_vars)), scale_vars))

  x <- c(x)
  if (is.null(names(x)))
  {
    if (length(x) == 1L)
      x <- rep(x, length(scale_vars))
    if (length(x) != length(scale_vars))
      stop("`", arg_name, "` must have length 1 or one entry per scaled raster",
           call. = FALSE)
    names(x) <- scale_vars
  }
  else
  {
    if (!all(scale_vars %in% names(x)))
      stop("Named `", arg_name, "` values must include all `scale_vars`",
           call. = FALSE)
    x <- x[scale_vars]
  }

  if (any(!is.finite(x)) || any(x <= 0))
    stop("`", arg_name, "` must contain finite positive values", call. = FALSE)

  x
}

.gaussian_scale_extent_diagonal <- function(stack)
{
  ext <- ext(stack)
  width <- ext$xmax - ext$xmin
  height <- ext$ymax - ext$ymin
  sqrt(width^2 + height^2)
}

.gaussian_scale_sigma_bounds <- function(surface, scale_vars,
                                         sigma_lower = NULL,
                                         sigma_upper = NULL)
{
  if (!length(scale_vars))
    return(list(lower = setNames(numeric(), character()),
                upper = setNames(numeric(), character())))

  stack <- .as_spatraster(surface$stack)
  mean_res <- mean(abs(res(stack[[1]])))

  lower_default <- mean_res / 2
  upper_default <- min(nrow(stack), ncol(stack)) * mean_res / 6

  lower <- .coerce_gaussian_scale_bound(sigma_lower, scale_vars,
                                        lower_default, "sigma_lower")
  upper <- .coerce_gaussian_scale_bound(sigma_upper, scale_vars,
                                        upper_default, "sigma_upper")

  if (any(upper > upper_default))
    warning("`sigma_upper` exceeds the three-sigma support of the truncated Gaussian kernel (",
            signif(upper_default, 4), " map units). Large scales are truncated by the raster-sized window.",
            call. = FALSE)

  if (any(lower >= upper))
    stop("Each `sigma_lower` bound must be strictly less than `sigma_upper`",
         call. = FALSE)

  list(lower = lower, upper = upper)
}

.gaussian_scale_conversion <- function(surface, scale_vars,
                                       sigma_conversion = c("cell", "map"),
                                       sigma_conversion_factor = NULL)
{
  sigma_conversion <- match.arg(sigma_conversion)
  if (!length(scale_vars))
    return(setNames(numeric(), character()))

  if (!is.null(sigma_conversion_factor))
    return(.coerce_gaussian_scale_bound(sigma_conversion_factor, scale_vars,
                                        1, "sigma_conversion_factor"))

  stack <- .as_spatraster(surface$stack)
  values <- vapply(scale_vars, function(nm) {
    if (identical(sigma_conversion, "map"))
      return(1)
    mean(abs(res(stack[[nm]])))
  }, numeric(1))
  setNames(values, scale_vars)
}

.fft_pad_matrix <- function(x, nrow_pad, ncol_pad)
{
  out <- matrix(0, nrow_pad, ncol_pad)
  out[seq_len(nrow(x)), seq_len(ncol(x))] <- x
  out
}

.fft_convolution_crop <- function(fft_x, fft_k, prep)
{
  conv_full <- Re(fft(fft_x * fft_k, inverse = TRUE)) /
    (prep$nrow_pad * prep$ncol_pad)
  conv_full[prep$i1:prep$i2, prep$j1:prep$j2, drop = FALSE]
}

.gaussian_scale_prepare_layer <- function(layer, rowcol)
{
  mat <- as.matrix(layer, wide = TRUE)
  mask <- is.finite(mat)
  values0 <- mat
  values0[!mask] <- 0

  nr <- nrow(mat)
  nc <- ncol(mat)
  nrow_pad <- nr + nr - 1L
  ncol_pad <- nc + nc - 1L
  center_row <- ceiling(nr / 2)
  center_col <- ceiling(nc / 2)
  y_res <- abs(res(layer)[2])
  x_res <- abs(res(layer)[1])

  row_offset <- (seq_len(nr) - center_row) * y_res
  col_offset <- (seq_len(nc) - center_col) * x_res
  dist2 <- outer(row_offset^2, col_offset^2, `+`)

  list(
    nrow = nr,
    ncol = nc,
    nrow_pad = nrow_pad,
    ncol_pad = ncol_pad,
    i1 = ceiling(nr / 2),
    i2 = ceiling(nr / 2) + nr - 1L,
    j1 = ceiling(nc / 2),
    j2 = ceiling(nc / 2) + nc - 1L,
    dist2 = dist2,
    rowcol = rowcol,
    na_mask = !mask,
    value_fft = fft(.fft_pad_matrix(values0, nrow_pad, ncol_pad)),
    mask_fft = fft(.fft_pad_matrix(mask * 1, nrow_pad, ncol_pad)),
    raw_active = mat[cbind(rowcol[, 1], rowcol[, 2])]
  )
}

.gaussian_scale_kernel_fft <- function(prep, sigma)
{
  sigma2 <- sigma^2
  ratio <- prep$dist2 / sigma2
  kernel <- exp(-prep$dist2 / (2 * sigma2))
  dkernel <- kernel * ratio / sigma
  d2kernel <- kernel * (ratio^2 - 3 * ratio) / sigma2

  list(
    kernel_fft = fft(.fft_pad_matrix(kernel, prep$nrow_pad, prep$ncol_pad)),
    dkernel_fft = fft(.fft_pad_matrix(dkernel, prep$nrow_pad, prep$ncol_pad)),
    d2kernel_fft = fft(.fft_pad_matrix(d2kernel, prep$nrow_pad, prep$ncol_pad))
  )
}

.gaussian_scale_standardize <- function(x, dx, d2x)
{
  keep <- is.finite(x)
  x_keep <- x[keep]
  dx_keep <- dx[keep]
  d2x_keep <- d2x[keep]

  mu <- mean(x_keep)
  dmu <- mean(dx_keep)
  d2mu <- mean(d2x_keep)

  centered <- x_keep - mu
  dcentered <- dx_keep - dmu
  d2centered <- d2x_keep - d2mu

  if (length(x_keep) <= 1L)
  {
    scale <- 1
    dscale <- 0
    d2scale <- 0
  }
  else
  {
    variance <- sum(centered^2) / (length(x_keep) - 1L)
    if (!is.finite(variance) || variance <= 0)
    {
      scale <- 1
      dscale <- 0
      d2scale <- 0
    }
    else
    {
      dvariance <- 2 * sum(centered * dcentered) / (length(x_keep) - 1L)
      d2variance <- 2 * sum(dcentered^2 + centered * d2centered) /
        (length(x_keep) - 1L)

      scale <- sqrt(variance)
      dscale <- dvariance / (2 * scale)
      d2scale <- d2variance / (2 * scale) - dvariance^2 / (4 * scale^3)
    }
  }

  out <- x
  dout <- dx
  d2out <- d2x

  out[keep] <- centered / scale
  dout[keep] <- dcentered / scale - centered * dscale / scale^2
  d2out[keep] <- d2centered / scale -
    2 * dcentered * dscale / scale^2 -
    centered * d2scale / scale^2 +
    2 * centered * dscale^2 / scale^3

  list(value = out, deriv = dout, second = d2out,
       center = mu, scale = scale, dcenter = dmu, dscale = dscale,
       d2center = d2mu, d2scale = d2scale)
}

.gaussian_reference_standardize <- function(value, reference) {
  ref <- .gaussian_scale_standardize(reference$value, reference$deriv, reference$second)
  x <- value$value - ref$center
  dx <- value$deriv - ref$dcenter
  d2x <- value$second - ref$d2center
  list(value = x / ref$scale,
    deriv = dx / ref$scale - x * ref$dscale / ref$scale^2,
    second = d2x / ref$scale - 2 * dx * ref$dscale / ref$scale^2 -
      x * ref$d2scale / ref$scale^2 + 2 * x * ref$dscale^2 / ref$scale^3)
}

.gaussian_scale_layer_values <- function(prep, sigma, standardize = TRUE)
{
  if (!is.finite(sigma) || sigma <= 0)
    stop("All sigma parameters must be finite and strictly positive", call. = FALSE)

  kernel <- .gaussian_scale_kernel_fft(prep, sigma)

  num <- .fft_convolution_crop(prep$value_fft, kernel$kernel_fft, prep)
  den <- .fft_convolution_crop(prep$mask_fft, kernel$kernel_fft, prep)
  dnum <- .fft_convolution_crop(prep$value_fft, kernel$dkernel_fft, prep)
  dden <- .fft_convolution_crop(prep$mask_fft, kernel$dkernel_fft, prep)
  d2num <- .fft_convolution_crop(prep$value_fft, kernel$d2kernel_fft, prep)
  d2den <- .fft_convolution_crop(prep$mask_fft, kernel$d2kernel_fft, prep)

  smooth <- num / den
  dsmooth <- (dnum * den - num * dden) / den^2
  d2smooth <- d2num / den -
    num * d2den / den^2 -
    2 * dnum * dden / den^2 +
    2 * num * dden^2 / den^3

  smooth[den <= 0] <- NA_real_
  dsmooth[den <= 0] <- NA_real_
  d2smooth[den <= 0] <- NA_real_
  smooth[prep$na_mask] <- NA_real_
  dsmooth[prep$na_mask] <- NA_real_
  d2smooth[prep$na_mask] <- NA_real_

  idx <- cbind(prep$rowcol[, 1], prep$rowcol[, 2])
  value <- smooth[idx]
  deriv <- dsmooth[idx]
  second <- d2smooth[idx]

  if (isTRUE(standardize))
    return(.gaussian_scale_standardize(value, deriv, second))

  list(value = value, deriv = deriv, second = second)
}

.gaussian_scale_conductance_default <- function(beta_names, scale_vars,
                                                sigma_bounds, sigma_conversion,
                                                surface)
{
  sigma_names <- paste0("sigma.", scale_vars)
  out <- rep(0, length(beta_names) + length(scale_vars))
  names(out) <- c(beta_names, sigma_names)

  if (length(scale_vars))
  {
    start_sigma <- pmin(
      pmax(mean(abs(res(surface$stack[[1]]))), sigma_bounds$lower),
      sigma_bounds$upper
    )
    out[sigma_names] <- start_sigma / sigma_conversion[scale_vars]
  }

  out
}

.gaussian_scale_external_scale <- function(beta_names, scale_vars, sigma_conversion)
{
  out <- rep(1, length(beta_names) + length(scale_vars))
  names(out) <- c(beta_names, paste0("sigma.", scale_vars))
  if (length(scale_vars))
    out[paste0("sigma.", scale_vars)] <- sigma_conversion[scale_vars]
  out
}

.gaussian_scale_plot_label <- function(var, scaled, scale_meta)
{
  has_original_scale <- !is.null(scale_meta) && var %in% names(scale_meta)
  if (scaled && has_original_scale)
    return(paste0(var, " (smoothed original scale)"))
  if (scaled)
    return(paste0(var, " (smoothed scale)"))
  if (has_original_scale)
    return(paste0(var, " (original scale)"))
  # Without scaling metadata the axis shows the layer's own values.
  var
}

.gaussian_scale_plot_mapping <- function(values, var, scaled, scale_meta)
{
  has_original_scale <- !is.null(scale_meta) && var %in% names(scale_meta)
  if (!has_original_scale)
    return(list(values = values,
                intercept = 0,
                slope = 1,
                label = .gaussian_scale_plot_label(var, scaled, scale_meta)))

  center <- unname(scale_meta[[var]][["center"]])
  scale <- unname(scale_meta[[var]][["scale"]])
  list(values = center + scale * values,
       intercept = center,
       slope = scale,
       label = .gaussian_scale_plot_label(var, scaled, scale_meta))
}

.gaussian_scale_build_base_state <- function(theta, plot_context)
{
  vars <- plot_context$vars
  chosen_scale_vars <- plot_context$scale_vars
  sigma_names <- plot_context$sigma_names
  sigma_conversion <- plot_context$sigma_conversion
  layer_preps <- plot_context$layer_preps
  standardize <- isTRUE(plot_context$standardize)
  scale_meta <- plot_context$scale_meta

  sigma_internal <- theta[sigma_names]
  sigma_map <- if (length(chosen_scale_vars))
    setNames(
      unname(sigma_internal) * unname(sigma_conversion[chosen_scale_vars]),
      chosen_scale_vars
    )
  else
    setNames(numeric(), character())

  base_model <- setNames(vector("list", length(vars)), vars)
  base_original <- setNames(vector("list", length(vars)), vars)
  base_deriv <- setNames(vector("list", length(vars)), vars)
  base_second <- setNames(vector("list", length(vars)), vars)
  back_transform <- setNames(vector("list", length(vars)), vars)

  for (nm in vars)
  {
    zeros <- rep(0, length(layer_preps[[nm]]$raw_active))
    if (nm %in% chosen_scale_vars)
    {
      layer_raw <- .gaussian_scale_layer_values(
        prep = layer_preps[[nm]],
        sigma = sigma_map[[nm]],
        standardize = FALSE
      )
      raw_value <- layer_raw$value
      deriv_raw <- layer_raw$deriv * sigma_conversion[[nm]]
      second_raw <- layer_raw$second * sigma_conversion[[nm]]^2
    }
    else
    {
      raw_value <- layer_preps[[nm]]$raw_active
      deriv_raw <- zeros
      second_raw <- zeros
    }

    plot_map <- .gaussian_scale_plot_mapping(raw_value, nm,
                                             scaled = nm %in% chosen_scale_vars,
                                             scale_meta = scale_meta)
    base_original[[nm]] <- plot_map$values

    if (standardize)
    {
      scaled_value <- .gaussian_scale_standardize(raw_value, deriv_raw, second_raw)
      center <- mean(raw_value[is.finite(raw_value)])
      scale <- sd(raw_value[is.finite(raw_value)])
      if (!is.finite(scale) || scale <= 0)
        scale <- 1

      base_model[[nm]] <- scaled_value$value
      base_deriv[[nm]] <- scaled_value$deriv
      base_second[[nm]] <- scaled_value$second
      back_transform[[nm]] <- list(
        intercept = plot_map$intercept + plot_map$slope * center,
        slope = plot_map$slope * scale,
        label = plot_map$label,
        rug = plot_map$values
      )
    }
    else
    {
      base_model[[nm]] <- raw_value
      base_deriv[[nm]] <- deriv_raw
      base_second[[nm]] <- second_raw
      back_transform[[nm]] <- list(
        intercept = plot_map$intercept,
        slope = plot_map$slope,
        label = plot_map$label,
        rug = plot_map$values
      )
    }
  }

  list(
    model = as.data.frame(base_model, stringsAsFactors = FALSE),
    original = as.data.frame(base_original, stringsAsFactors = FALSE),
    deriv = base_deriv,
    second = base_second,
    back_transform = back_transform
  )
}

.gaussian_scale_design_matrix <- function(base_data, term_specs)
{
  eval_env <- .gaussian_scale_eval_environment(as.list(base_data))
  X <- matrix(0, nrow = nrow(base_data), ncol = length(term_specs))
  colnames(X) <- vapply(term_specs, `[[`, character(1), "label")
  for (col in seq_along(term_specs))
    X[, col] <- .gaussian_scale_eval_expression(term_specs[[col]]$expr, eval_env)
  X
}

.gaussian_scale_marginal_data <- function(theta, vcov, quantile, n,
                                          plot_context,
                                          response_components = NULL,
                                          graph_data = NULL,
                                          marginal_covariates = NULL,
                                          support_rows = NULL,
                                          support_probs = c(0, 1),
                                          clamp_vars = NULL)
{
  theta <- c(theta)
  vcov <- as.matrix(vcov)
  if (is.null(rownames(vcov)) || is.null(colnames(vcov)))
    dimnames(vcov) <- list(names(theta), names(theta))
  beta_names <- plot_context$beta_names
  beta <- theta[beta_names]
  vcov_beta <- vcov[beta_names, beta_names, drop = FALSE]
  base_state <- .gaussian_scale_build_base_state(theta, plot_context)
  term_specs <- plot_context$spec$term_specs
  z <- qnorm((1 + quantile) / 2)

  if (!is.null(response_components))
  {
    if (is.null(graph_data))
      stop("`graph_data` is required for Gaussian response-scale marginal plots",
           call. = FALSE)
    N <- nrow(base_state$model)
    Zn <- .graph_rhs(graph_data, N)
  }

  plot_labels <- vapply(plot_context$vars,
                        function(nm) base_state$back_transform[[nm]]$label,
                        character(1))
  plot_vars <- .select_marginal_covariates(marginal_covariates,
                                           plot_context$vars,
                                           labels = plot_labels)

  if (!is.null(support_rows))
  {
    support_probs <- .normalize_support_probs(support_probs)
    support_rows <- sort(unique(as.integer(support_rows)))
    support_rows <- support_rows[is.finite(support_rows) &
                                   support_rows >= 1L &
                                   support_rows <= nrow(base_state$model)]
    if (!length(support_rows))
      stop("Could not resolve valid `support_rows` for Gaussian marginal plotting.",
           call. = FALSE)

    if (is.null(clamp_vars))
      clamp_vars <- plot_context$vars
    clamp_vars <- intersect(unique(as.character(clamp_vars)), plot_context$vars)
    if (!length(clamp_vars))
      stop("No `clamp_vars` matched Gaussian plot covariates.",
           call. = FALSE)

    for (nm in clamp_vars)
    {
      limits <- stats::quantile(base_state$model[[nm]][support_rows],
                                probs = support_probs,
                                na.rm = TRUE,
                                names = FALSE)
      if (any(!is.finite(limits)))
        stop("Support bounds are non-finite for Gaussian covariate `", nm, "`.",
             call. = FALSE)
      limits <- sort(as.numeric(limits))
      base_state$model[[nm]] <- pmin(pmax(base_state$model[[nm]], limits[1]),
                                     limits[2])
    }
  }

  curves <- vector("list", length(plot_vars))
  rugs <- vector("list", length(plot_vars))
  names(curves) <- names(rugs) <- plot_vars

  for (nm in plot_vars)
  {
    x_range <- range(base_state$model[[nm]])
    x_seq <- seq(x_range[1], x_range[2], length.out = as.integer(n))
    estimates <- lower <- upper <- numeric(length(x_seq))
    solver_reuse_state <- NULL

    for (i in seq_along(x_seq))
    {
      eval_data <- base_state$model
      eval_data[[nm]] <- x_seq[i]
      X <- .gaussian_scale_design_matrix(eval_data, term_specs)
      eta <- as.vector(X %*% beta)

      if (is.null(response_components))
      {
        eta_hat <- mean(eta)
        grad_beta <- colMeans(X)
        se_i <- sqrt(.marginal_variance(grad_beta, vcov_beta))

        estimates[i] <- exp(eta_hat)
        lower[i] <- exp(eta_hat - z * se_i)
        upper[i] <- exp(eta_hat + z * se_i)
      }
      else
      {
        conductance <- exp(eta)
        conductance <- .validate_conductance_values(
          conductance,
          context = "gaussian_smoothed_loglinear_conductance()"
        )
        point <- .marginal_response_point(conductance, conductance * X, graph_data,
          Zn, response_components, vcov_beta, z, solver_reuse_state)
        estimates[i] <- point$est
        lower[i] <- point$lower
        upper[i] <- point$upper
        solver_reuse_state <- point$reuse
      }
    }

    bt <- base_state$back_transform[[nm]]
    curves[[nm]] <- data.frame(
      covariate = bt$label,
      x = bt$intercept + bt$slope * x_seq,
      est = estimates,
      lower = pmin(lower, upper),
      upper = pmax(lower, upper)
    )
    rug_model <- if (!is.null(support_rows))
      base_state$model[[nm]][support_rows]
    else
      base_state$model[[nm]]
    rugs[[nm]] <- data.frame(covariate = bt$label,
                             x = bt$intercept + bt$slope * rug_model)
  }

  curve_data <- do.call(rbind, curves)
  rug_data <- do.call(rbind, rugs)
  curve_data$covariate <- factor(
    curve_data$covariate,
    levels = vapply(curves, function(z) z$covariate[1], character(1))
  )
  rug_data$covariate <- factor(rug_data$covariate,
                               levels = levels(curve_data$covariate))

  list(curve_data = curve_data, rug_data = rug_data)
}

.gaussian_scale_eval_environment <- function(values)
{
  env <- list2env(values, parent = baseenv())
  env$I <- function(x) x
  env
}

.gaussian_scale_eval_expression <- function(expr, env)
  eval(expr, envir = env)

.gaussian_scale_probability_label <- function(probability)
  gsub("\\.", "_", sprintf("%g", 100 * probability))

.gaussian_scale_unit_suffix <- function(unit)
  gsub("[^[:alnum:]_]+", "_", tolower(unit))

#' Log-linear conductance model with estimated Gaussian smoothing scales
#'
#' Creates a conductance-model factory that smooths selected raster layers with a
#' native Gaussian FFT operator and treats the corresponding Gaussian scale
#' parameters as part of the optimized conductance parameter vector.
#'
#' @param surface A \code{\link{conductance_surface}} object created with
#'   \code{saveStack = TRUE}. The retained raster stack is used as the native
#'   smoothing domain during optimization.
#' @param scale_vars Optional character vector naming the raster layers whose
#'   Gaussian smoothing scales should be estimated. Defaults to all numeric
#'   raster variables present in the model formula.
#' @param standardize Should each smoothed layer be centered and scaled across
#'   the active graph cells at every parameter evaluation? Default \code{TRUE}.
#'   This is separate from \code{\link{scale_covariates}}: the raw raster is
#'   smoothed first, then the smoothed active-cell values are standardized
#'   internally.
#' @param sigma_lower,sigma_upper Optional lower and upper bounds for the
#'   Gaussian scale parameters on their natural distance scale. Scalar values
#'   are recycled across all scaled rasters; named vectors may be used to set
#'   different bounds by raster name. When omitted, \code{sigma_lower} defaults
#'   to half of the mean raster cell width and \code{sigma_upper} defaults to
#'   one sixth of the smaller raster dimension in cells times the mean cell
#'   width. The Gaussian kernel uses a raster-sized window; larger explicit
#'   upper bounds issue a warning because more of the kernel is truncated.
#' @param sigma_conversion Internal scaling applied during optimization.
#'   \code{"cell"} (default) rescales each sigma parameter by the mean cell
#'   width of its raster layer so optimization happens in approximate cell
#'   units, while reported coefficients are converted back to map units.
#'   \code{"map"} leaves the optimization on the native map-unit scale.
#' @param sigma_conversion_factor Optional positive scalar or named vector used
#'   to override the default sigma conversion factors. This is most useful when
#'   you want optimization to happen in user-defined distance units while still
#'   reporting fitted sigma values in map units.
#'
#' @details
#' This is a scale-aware extension of \code{\link{loglinear_conductance}}.
#' Factory settings are evaluated when the factory is created, so factories
#' constructed in a loop retain their own raster choices and scale bounds.
#' Given a model formula such as
#' \code{~ altitude * forestcover + I(altitude^2)}, the fitted parameter vector
#' contains both conductance coefficients and one natural-scale \code{sigma}
#' parameter for each scaled raster layer. The spatial kernel is Gaussian and is
#' evaluated with an FFT-based normalized convolution over the retained raster
#' stack from \code{surface}. The smoothing domain is fixed within each graph
#' evaluation, which keeps the sigma derivatives smooth during optimization.
#' When \code{\link{terradish}} is run with
#' \code{approximation = "coarse_raster"}, the smoother is rebuilt on each
#' coarse graph while preserving the full-resolution sigma bounds and
#' conversion so coarse-stage starts remain interpretable in map units.
#' Internally, the sigma parameters may be optimized on a converted scale
#' (for example, approximate cell widths) and are then converted back to map
#' units before they are returned to users.
#' These parameters describe Gaussian smoothing of the supplied raster in its
#' map units. They are not direct estimates of dispersal distance, movement
#' distance, home-range size, or the scale of a causal ecological process.
#'
#' Unlike the standard fixed-raster workflow, pre-scaling with
#' \code{\link{scale_covariates}} is unnecessary when
#' \code{standardize = TRUE}: the supplied raster is smoothed at each proposed
#' \code{sigma}, then its active-cell values are centered and scaled. Because
#' \code{scale_covariates} applies a positive affine transformation to each
#' layer, pre-scaling gives the same standardized smoothed values up to
#' numerical tolerance. Supplying original values keeps the preprocessing and
#' coefficient interpretation clear. With \code{standardize = FALSE},
#' pre-scaling changes the covariate and coefficient units.
#' With the default standardization, a coefficient is relative log conductance
#' per standard deviation of the smoothed layer at the current sigma. The
#' layer is re-standardized at every candidate sigma during fitting. The
#' half-cell lower bound still smooths; near the upper bound, the smoothed
#' layer acts as a broad spatial trend. Dispersal averaging can favor a positive
#' sigma even when no separate ecological scale of effect exists.
#'
#' The Gaussian kernel is truncated to a raster-sized window. The default
#' upper bound keeps approximately three sigma inside half the smaller raster
#' dimension; increasing it cannot recover kernel mass outside that window.
#' Inspect \code{summary(fit)$sigma_table} for bound flags and
#' \code{\link{gaussian_scale_profile}} for profile intervals. Scale estimates
#' do not receive z or p values because zero is outside the fitting interval.
#' Wald intervals are truncated at the bounds; a bound-limited interval does
#' not demonstrate a precisely identified scale.
#'
#' The current implementation supports numeric raster formulas built from raw
#' raster names, interactions, and polynomial/arithmetic terms that can be
#' differentiated analytically by \code{\link[stats:deriv]{D}} after smoothing the base
#' raster layers. Factor-valued raster layers are rejected because Gaussian
#' smoothing is only defined here for numeric rasters; use an unscaled fixed
#' conductance model if you need categorical raster predictors.
#'
#' For this conductance model, \code{\link{terradish}} always selects
#' \code{optimizer = "bfgs"} when \code{optimizer = "auto"}, whatever the
#' number of parameters, and leverage /
#' \code{partial_X} calculations are currently disabled because the current
#' leverage machinery assumes a one-to-one mapping between fitted conductance
#' parameters and design-matrix covariates, which does not hold once separate
#' Gaussian \code{sigma} parameters are introduced.
#'
#' @return A function of class \code{terradish_conductance_model_factory} that
#'   can be supplied as the \code{conductance_model=} argument to
#'   \code{\link{terradish}}.
#'
#' @section Worked example:
#' See \code{vignette("v07-gaussian-scale-optimization", package = "terradish")}
#' for fitting, plotting, and interpreting smoothing scales on the pond landscape.
#'
#' @seealso \code{\link{gaussian_scale_summary}} and
#'   \code{\link{gaussian_scale_profile}} to read the fitted scales,
#'   \code{\link{terradish_scale_optim}} for an outer search with other
#'   kernels, \code{\link{loglinear_conductance}}
#'
#' @family conductance models
#' @family spatial scale
#'
#' @examples
#' \donttest{
#' data(melip)
#' forestcover <- terra::unwrap(melip.forestcover)
#' coords <- terra::unwrap(melip.coords)
#'
#' # Name the layer, but do not scale it: the Gaussian model smooths the raw
#' # raster first and then standardizes internally.
#' names(forestcover) <- "forestcover"
#'
#' # Coarsened so the example runs quickly: the raster is re-smoothed at every
#' # candidate sigma. Use the full resolution in a real analysis.
#' forestcover <- terra::aggregate(forestcover, fact = 3, na.rm = TRUE)
#'
#' # Keep one site per raster cell (some melip sites share a cell). The
#' # cells of a twice-coarser grid are used so that the coarse-raster warm
#' # start below also has one site per cell.
#' coarse <- terra::aggregate(forestcover, fact = 2, na.rm = TRUE)
#' keep <- !duplicated(terra::cellFromXY(coarse, terra::crds(coords)))
#' Fst <- melip.Fst[keep, keep]
#' surface <- conductance_surface(forestcover, coords[keep], saveStack = TRUE)
#'
#' gaussian_model <- gaussian_smoothed_loglinear_conductance(surface)
#' fit <- terradish(
#'   Fst ~ forestcover,
#'   data = surface,
#'   conductance_model = gaussian_model,
#'   measurement_model = mlpe,
#'   optimizer = "auto"
#' )
#'
#' # coef() holds the log-conductance coefficient (per SD of the smoothed
#' # layer) and sigma.forestcover, the smoothing scale in map units (degrees
#' # for these unprojected rasters).
#' coef(fit)
#' # Roughly 111 km per degree near the equator converts the scale to km.
#' gaussian_scale_summary(fit, distance_per_map_unit = 111,
#'                        distance_unit = "km")
#' plot(fit, type = "sigma", distance_per_map_unit = 111,
#'      distance_unit = "km")
#'
#' # On a full-resolution raster, a coarse-raster warm start cuts the cost of
#' # the scale search. With exact_refine = TRUE the reported fit is refined
#' # back on the original graph, so the estimates stay exact.
#' fit_coarse <- terradish(
#'   Fst ~ forestcover,
#'   data = surface,
#'   conductance_model = gaussian_model,
#'   measurement_model = mlpe,
#'   approximation = "coarse_raster",
#'   approximation_control = list(factor = 2, exact_refine = TRUE),
#'   optimizer = "auto"
#' )
#' }
#'
#' @export
gaussian_smoothed_loglinear_conductance <- function(surface,
                                                    scale_vars = NULL,
                                                    standardize = TRUE,
                                                    sigma_lower = NULL,
                                                    sigma_upper = NULL,
                                                    sigma_conversion = c("cell", "map"),
                                                    sigma_conversion_factor = NULL)
{
  stopifnot(inherits(surface, c("terradish_graph", "radish_graph")))
  if (is.null(surface$stack))
    stop("`surface` must retain its raster stack; use `conductance_surface(..., saveStack = TRUE)`",
         call. = FALSE)
  sigma_conversion <- match.arg(sigma_conversion)

  # Bind settings now; otherwise factories made in a loop can all read the
  # loop variable's final value when they are first used.
  force(scale_vars)
  force(standardize)
  force(sigma_lower)
  force(sigma_upper)
  force(sigma_conversion_factor)

  stack <- .as_spatraster(surface$stack)
  active_cells <- cellFromXY(stack[[1L]], surface$vertex_coordinates)
  rowcol <- rowColFromCell(stack[[1L]], active_cells)
  scale_meta <- attr(stack, "terradish_scale", exact = TRUE)
  training_crs <- terra::crs(stack)
  training_geometry <- c(as.vector(ext(stack)), res(stack), nrow(stack), ncol(stack))
  # terra external pointers cannot be restored from an ordinary RDS. Keep
  # a portable copy for refitting and profiling after serialization.
  surface$stack <- terra::wrap(stack)
  rm(stack)
  reference_preps <- NULL

  factory <- function(formula, x)
  {
    if (!identical(x, surface$x))
      stop("Use this Gaussian factory with its original raster graph. ",
           "Build a new factory for a different landscape.", call. = FALSE)
    stack <- .as_spatraster(surface$stack)
    attr(stack, "terradish_scale") <- scale_meta
    current_surface <- surface
    current_surface$stack <- stack
    spec <- .gaussian_scale_formula_spec(formula, names(stack))
    vars <- spec$raw_vars
    chosen_scale_vars <- .validate_gaussian_scale_vars(scale_vars, vars)

    if (any(vapply(vars, function(nm) is.factor(x[[nm]]), logical(1))))
      stop("Factor-valued raster layers are not supported by `gaussian_smoothed_loglinear_conductance()`. ",
           "Use numeric rasters only, or fit categorical rasters with an unscaled fixed conductance model.",
           call. = FALSE)

    layer_preps <- lapply(vars, function(nm)
      .gaussian_scale_prepare_layer(stack[[nm]], rowcol))
    names(layer_preps) <- vars

    beta_names <- spec$term_labels
    sigma_names <- paste0("sigma.", chosen_scale_vars)
    sigma_bounds <- .gaussian_scale_sigma_bounds(
      surface = current_surface,
      scale_vars = chosen_scale_vars,
      sigma_lower = sigma_lower,
      sigma_upper = sigma_upper
    )
    sigma_conversion_values <- .gaussian_scale_conversion(
      surface = current_surface,
      scale_vars = chosen_scale_vars,
      sigma_conversion = sigma_conversion,
      sigma_conversion_factor = sigma_conversion_factor
    )
    default <- .gaussian_scale_conductance_default(
      beta_names = beta_names,
      scale_vars = chosen_scale_vars,
      sigma_bounds = sigma_bounds,
      sigma_conversion = sigma_conversion_values,
      surface = current_surface
    )
    parameter_scale <- .gaussian_scale_external_scale(
      beta_names = beta_names,
      scale_vars = chosen_scale_vars,
      sigma_conversion = sigma_conversion_values
    )

    lower <- rep(-Inf, length(default))
    upper <- rep(Inf, length(default))
    names(lower) <- names(upper) <- names(default)
    if (length(chosen_scale_vars))
    {
      lower[sigma_names] <- sigma_bounds$lower[chosen_scale_vars] / sigma_conversion_values[chosen_scale_vars]
      upper[sigma_names] <- sigma_bounds$upper[chosen_scale_vars] / sigma_conversion_values[chosen_scale_vars]
    }

    conductance_model <- function(theta)
    {
      theta <- c(theta)
      stopifnot(length(theta) == length(default))
      names(theta) <- names(default)

      beta <- theta[beta_names]
      sigma_internal <- theta[sigma_names]
      sigma_map <- setNames(
        unname(sigma_internal) * unname(sigma_conversion_values[chosen_scale_vars]),
        chosen_scale_vars
      )

      base_value <- setNames(vector("list", length(vars)), vars)
      base_deriv <- setNames(vector("list", length(vars)), vars)
      base_second <- setNames(vector("list", length(vars)), vars)

      for (nm in vars)
      {
        if (nm %in% chosen_scale_vars)
        {
          scaled <- .gaussian_scale_layer_values(
            prep = layer_preps[[nm]],
            sigma = sigma_map[[nm]],
            standardize = standardize && is.null(reference_preps)
          )
          if (isTRUE(standardize) && !is.null(reference_preps)) {
            reference <- .gaussian_scale_layer_values(reference_preps[[nm]],
              sigma_map[[nm]], standardize = FALSE)
            scaled <- .gaussian_reference_standardize(scaled, reference)
          }
          base_value[[nm]] <- scaled$value
          base_deriv[[nm]] <- scaled$deriv * sigma_conversion_values[[nm]]
          base_second[[nm]] <- scaled$second * sigma_conversion_values[[nm]]^2
        }
        else
        {
          values <- layer_preps[[nm]]$raw_active
          zeros <- rep(0, length(values))
          if (isTRUE(standardize))
          {
            centered <- if (is.null(reference_preps))
              .gaussian_scale_standardize(values, zeros, zeros) else {
                ref <- reference_preps[[nm]]$raw_active
                .gaussian_reference_standardize(
                  list(value = values, deriv = zeros, second = zeros),
                  list(value = ref, deriv = rep(0, length(ref)), second = rep(0, length(ref))))
              }
            values <- centered$value
          }
          base_value[[nm]] <- values
          base_deriv[[nm]] <- zeros
          base_second[[nm]] <- zeros
        }
      }

      eval_env <- .gaussian_scale_eval_environment(base_value)
      n <- nrow(surface$x)
      p <- length(beta_names)
      q <- length(chosen_scale_vars)

      X <- matrix(0, nrow = n, ncol = p)
      colnames(X) <- beta_names

      dX <- setNames(vector("list", q), chosen_scale_vars)
      d2X <- setNames(vector("list", q), chosen_scale_vars)
      for (j in chosen_scale_vars)
      {
        dX[[j]] <- matrix(0, nrow = n, ncol = p)
        colnames(dX[[j]]) <- beta_names
        d2X[[j]] <- setNames(vector("list", q), chosen_scale_vars)
        for (k in chosen_scale_vars)
        {
          d2X[[j]][[k]] <- matrix(0, nrow = n, ncol = p)
          colnames(d2X[[j]][[k]]) <- beta_names
        }
      }

      for (col in seq_along(spec$term_specs))
      {
        term <- spec$term_specs[[col]]
        X[, col] <- .gaussian_scale_eval_expression(term$expr, eval_env)

        for (j in chosen_scale_vars)
        {
          partial1 <- .gaussian_scale_eval_expression(term$first[[j]], eval_env)
          dX[[j]][, col] <- partial1 * base_deriv[[j]]
        }

        for (j in chosen_scale_vars)
        {
          partial1_j <- .gaussian_scale_eval_expression(term$first[[j]], eval_env)
          for (k in chosen_scale_vars)
          {
            partial2 <- .gaussian_scale_eval_expression(term$second[[j]][[k]], eval_env)
            d2X[[j]][[k]][, col] <- if (identical(j, k))
              partial2 * base_deriv[[j]]^2 + partial1_j * base_second[[j]]
            else
              partial2 * base_deriv[[j]] * base_deriv[[k]]
          }
        }
      }

      if (qr(X)$rank < ncol(X))
        stop("Gaussian scale-aware conductance design matrix is rank deficient at the current sigma",
             call. = FALSE)

      linpred <- as.vector(X %*% beta)
      conductance <- exp(linpred)
      conductance <- .validate_conductance_values(
        conductance,
        context = "gaussian_smoothed_loglinear_conductance()"
      )

      linpred_grad <- matrix(0, nrow = n, ncol = length(default))
      colnames(linpred_grad) <- names(default)
      linpred_grad[, beta_names] <- X

      if (length(chosen_scale_vars))
      {
        for (j in seq_along(chosen_scale_vars))
        {
          sigma_var <- chosen_scale_vars[j]
          linpred_grad[, sigma_names[j]] <- as.vector(dX[[sigma_var]] %*% beta)
        }
      }

      df__dtheta_matrix <- conductance * linpred_grad

      d2_linpred <- function(k, l)
      {
        par_k <- names(default)[k]
        par_l <- names(default)[l]

        beta_k <- match(par_k, beta_names, nomatch = 0L)
        beta_l <- match(par_l, beta_names, nomatch = 0L)
        sigma_k <- match(par_k, sigma_names, nomatch = 0L)
        sigma_l <- match(par_l, sigma_names, nomatch = 0L)

        if (beta_k > 0L && sigma_l > 0L)
          return(dX[[chosen_scale_vars[sigma_l]]][, beta_k])
        if (sigma_k > 0L && beta_l > 0L)
          return(dX[[chosen_scale_vars[sigma_k]]][, beta_l])
        if (sigma_k > 0L && sigma_l > 0L)
          return(as.vector(d2X[[chosen_scale_vars[sigma_k]]][[chosen_scale_vars[sigma_l]]] %*% beta))

        rep(0, n)
      }

      confint <- function(theta, vcov, quantile = 0.95,
                          scale = c("conductance", "linpred"))
      {
        scale <- match.arg(scale)
        linpred_sd <- sqrt(pmax(rowSums((linpred_grad %*% vcov) * linpred_grad), 0))
        ci <- linpred + qnorm((1 - quantile) / 2) * linpred_sd %*% t(c(1, -1))
        colnames(ci) <- c("lower", "upper")
        attr(ci, "quantile") <- quantile
        if (identical(scale, "linpred"))
          return(ci)
        exp(ci)
      }

      list(
        conductance = conductance,
        confint = confint,
        df__dx = function(k)
          stop("partial_X is not available for Gaussian scale-aware conductance",
               call. = FALSE),
        df__dtheta = function(k) df__dtheta_matrix[, k],
        df__dtheta_matrix = df__dtheta_matrix,
        d2f__dtheta_dtheta = function(k, l)
          conductance * (linpred_grad[, k] * linpred_grad[, l] + d2_linpred(k, l)),
        d2f__dtheta_dx = function(k, l)
          stop("partial_X is not available for Gaussian scale-aware conductance",
               call. = FALSE)
      )
    }

    class(conductance_model) <- c("terradish_conductance_model",
                                  "radish_conductance_model")
    attr(conductance_model, "default") <- default
    attr(conductance_model, "lower") <- lower
    attr(conductance_model, "upper") <- upper
    attr(conductance_model, "parameter_scale") <- parameter_scale
    attr(conductance_model, "supports_partial") <- FALSE
    attr(conductance_model, "link") <- "log"
    attr(conductance_model, "scale_vars") <- chosen_scale_vars
    attr(conductance_model, "gaussian_scale") <- TRUE
    attr(conductance_model, "gaussian_scale_plot_context") <- list(
      spec = spec,
      vars = vars,
      beta_names = beta_names,
      sigma_names = sigma_names,
      scale_vars = chosen_scale_vars,
      layer_preps = layer_preps,
      sigma_conversion = sigma_conversion_values,
      standardize = standardize,
      scale_meta = attr(stack, "terradish_scale", exact = TRUE)
    )
    attr(conductance_model, "gaussian_scale_info") <- list(
      scale_vars = chosen_scale_vars,
      lower = sigma_bounds$lower[chosen_scale_vars],
      upper = sigma_bounds$upper[chosen_scale_vars],
      conversion = sigma_conversion_values[chosen_scale_vars],
      conversion_mode = sigma_conversion,
      resolution = abs(res(stack[[1]])),
      extent_diagonal = .gaussian_scale_extent_diagonal(stack),
      is_lonlat = is.lonlat(stack),
      standardize = standardize
    )
    conductance_model
  }

  class(factory) <- c("terradish_conductance_model_factory",
                      "radish_conductance_model_factory")
  attr(factory, "rebuild_for_surface") <- function(formula, surface,
                                                   reference_model = NULL)
  {
    reference_info <- if (!is.null(reference_model))
      attr(reference_model, "gaussian_scale_info", exact = TRUE)
    else
      NULL

    if (is.null(reference_info))
    {
      stage_factory <- gaussian_smoothed_loglinear_conductance(
        surface,
        scale_vars = scale_vars,
        standardize = standardize,
        sigma_lower = sigma_lower,
        sigma_upper = sigma_upper,
        sigma_conversion = sigma_conversion,
        sigma_conversion_factor = sigma_conversion_factor
      )
    }
    else
    {
      # Keep sigma on the full-resolution parameterization so a warm-started
      # coarse sigma represents the same map-unit distance on every stage.
      stage_factory <- gaussian_smoothed_loglinear_conductance(
        surface,
        scale_vars = scale_vars,
        standardize = standardize,
        sigma_lower = reference_info$lower,
        sigma_upper = reference_info$upper,
        sigma_conversion = reference_info$conversion_mode,
        sigma_conversion_factor = reference_info$conversion
      )
    }

    stage_factory(formula, surface$x)
  }
  attr(factory, "default") <- NULL
  attr(factory, "validate_surface") <- function(data) {
    if (is.null(data$stack) || !identical(data$x, surface$x) ||
        !identical(data$vertex_coordinates, surface$vertex_coordinates))
      stop("The Gaussian factory requires its original raster graph. ",
           "Build a new factory for a different landscape.", call. = FALSE)
    stack <- .as_spatraster(data$stack)
    geometry <- c(as.vector(ext(stack)), res(stack), nrow(stack), ncol(stack))
    if (!identical(geometry, training_geometry) ||
        !identical(terra::crs(stack), training_crs))
      stop("The Gaussian factory's raster geometry or CRS differs from the fit graph.",
           call. = FALSE)
    invisible(TRUE)
  }
  attr(factory, "predict_for_surface") <- function(formula, surface, reference_model) {
    target_crs <- terra::crs(.as_spatraster(surface$stack))
    if (!identical(target_crs, training_crs) &&
        !(nzchar(target_crs) && nzchar(training_crs) &&
          isTRUE(terra::same.crs(target_crs, training_crs))))
      stop("Gaussian prediction requires the training raster CRS and map units.",
           call. = FALSE)
    info <- attr(reference_model, "gaussian_scale_info", exact = TRUE)
    context <- attr(reference_model, "gaussian_scale_plot_context", exact = TRUE)
    stage_factory <- gaussian_smoothed_loglinear_conductance(surface,
      scale_vars = info$scale_vars, standardize = info$standardize,
      sigma_lower = info$lower, sigma_upper = info$upper,
      sigma_conversion = info$conversion_mode, sigma_conversion_factor = info$conversion)
    # The newly created factory owns this environment; the fitted factory is
    # unchanged. Reference derivatives keep scale-parameter uncertainty valid.
    environment(stage_factory)$reference_preps <- context$layer_preps
    stage_factory(formula, surface$x)
  }
  attr(factory, "preferred_optimizer") <- "bfgs"
  attr(factory, "supports_partial") <- FALSE
  attr(factory, "requires_fixed_graph") <- TRUE
  attr(factory, "link") <- "log"
  attr(factory, "gaussian_scale") <- TRUE
  factory
}

#' Summarize fitted Gaussian smoothing scales
#'
#' Converts fitted Gaussian \code{sigma} parameters into map-unit, cell-based,
#' and Gaussian-kernel interpretation summaries for a fitted model produced with
#' \code{\link{gaussian_smoothed_loglinear_conductance}}.
#'
#' @param object A fitted \code{\link{terradish}} object using the Gaussian
#'   scale-aware conductance model.
#' @param probabilities Probabilities used to summarize the one-dimensional
#'   half-width and two-dimensional radial extent of the Gaussian kernel.
#' @param distance_per_map_unit Optional scalar conversion factor used to express
#'   \code{sigma} and the derived radii in user-supplied distance units. For
#'   example, if the raster CRS is in meters, use \code{distance_per_map_unit =
#'   0.001} and \code{distance_unit = "km"} to report kilometers.
#' @param distance_unit Optional label used when
#'   \code{distance_per_map_unit} is supplied.
#'
#' @details
#' The returned table always reports \code{sigma} on the raster's native map
#' scale and in raster cell widths. When sigma conversion is enabled during
#' fitting, the table also reports the internal optimization scale and its
#' conversion factor back to map units. For each probability \code{p},
#' \code{axis_*} gives the one-dimensional half-width
#' \eqn{\sigma \Phi^{-1}((1+p)/2)}, while \code{radial_*} gives the isotropic
#' two-dimensional radius \eqn{\sigma\sqrt{-2\log(1-p)}} containing
#' proportion \code{p} of the Gaussian kernel mass. Here \eqn{\Phi^{-1}} is
#' the standard normal quantile function and \eqn{\sigma} is the smoothing scale.
#' These quantities summarize the fitted raster-smoothing kernel. They are not
#' estimates of dispersal distance, movement distance, or home-range size.
#' Use \code{summary(object)$sigma_table} to inspect standard errors and
#' bound flags, and \code{confint(object)} for bound-truncated intervals;
#' smoothing scales have no
#' reported z or p values. Use \code{\link{gaussian_scale_profile}} when a
#' profile interval is needed. A positive scale can reflect dispersal
#' averaging, and even the half-cell lower bound applies some smoothing.
#'
#' If the retained raster is in longitude/latitude, the native-unit results are
#' in degrees. In that case, use a projected raster for direct distance
#' interpretation, or provide an approximate \code{distance_per_map_unit}
#' conversion if you need a quick descriptive summary. Without a conversion
#' the function warns once per session, and the \code{native_unit} column
#' reads \code{"degrees"} on every call.
#'
#' @return A data frame with one row per fitted \code{sigma} parameter.
#'   \code{covariate} identifies the layer. \code{sigma} is its fitted map-unit
#'   scale; \code{sigma_lower} and \code{sigma_upper} are fitting bounds.
#'   \code{sigma_internal}, \code{sigma_conversion}, and
#'   \code{sigma_conversion_mode} describe the optimization units.
#'   \code{native_unit} labels map units or degrees, and
#'   \code{sigma_cells_x}, \code{sigma_cells_y} express the scale in cell widths.
#'   Probability-specific \code{axis_*} and \code{radial_*} columns give the
#'   theoretical Gaussian distances described above, in native units and,
#'   when requested, converted units. They describe the untruncated Gaussian;
#'   retained raster windows can omit some of that mass.
#'
#' @seealso \code{\link{gaussian_smoothed_loglinear_conductance}},
#'   \code{\link{gaussian_scale_profile}}, \code{\link{plot.terradish}}
#'
#' @family spatial scale
#'
#' @examples
#' \donttest{
#' data(melip)
#' forestcover <- terra::unwrap(melip.forestcover)
#' coords <- terra::unwrap(melip.coords)
#' names(forestcover) <- "forestcover"
#'
#' # Coarsen the raster so the example runs quickly; the Gaussian model
#' # re-smooths the layer at every optimizer step, so cost scales with cell
#' # count. Use the full resolution in a real analysis.
#' forestcover <- terra::aggregate(forestcover, fact = 3, na.rm = TRUE)
#'
#' # Keep one site per raster cell (some melip sites share a cell).
#' keep <- !duplicated(terra::cellFromXY(forestcover, terra::crds(coords)))
#' Fst <- melip.Fst[keep, keep]
#'
#' # Feed the model the raw (unsmoothed, unstandardized) raster: it smooths and
#' # standardizes internally at each candidate sigma.
#' surface <- conductance_surface(forestcover, coords[keep], saveStack = TRUE)
#' fit <- terradish(Fst ~ forestcover,
#'                  data = surface,
#'                  conductance_model =
#'                    gaussian_smoothed_loglinear_conductance(surface),
#'                  measurement_model = leastsquares,
#'                  optimizer = "bfgs")
#'
#' # sigma is in map units. The melip rasters are unprojected, so those units
#' # are degrees; distance_per_map_unit rescales the reported distances
#' # (roughly 111 km per degree near the equator). Without a conversion the
#' # function warns that the scale is in degrees.
#' scales <- gaussian_scale_summary(fit, distance_per_map_unit = 111,
#'                                  distance_unit = "km")
#' scales
#' # One row per smoothed layer: sigma, its bounds, and the kernel radii.
#' scales[, c("covariate", "sigma", "sigma_lower", "sigma_upper")]
#' }
#'
#' @export
gaussian_scale_summary <- function(object,
                                   probabilities = c(0.5, 0.95),
                                   distance_per_map_unit = NULL,
                                   distance_unit = NULL)
{
  stopifnot(inherits(object, c("terradish", "radish")))

  info <- object$gaussian_scale_info
  if (is.null(info)) info <- attr(object$submodels$f, "gaussian_scale_info", exact = TRUE)
  if (is.null(info))
    stop("`object` was not fitted with `gaussian_smoothed_loglinear_conductance()`",
         call. = FALSE)

  theta <- coef(object)
  sigma_names <- paste0("sigma.", info$scale_vars)
  if (!length(sigma_names))
    stop("No Gaussian sigma parameters were estimated for this model",
         call. = FALSE)
  if (!all(sigma_names %in% names(theta)))
    stop("Could not locate the fitted sigma coefficients in `object`",
         call. = FALSE)

  probabilities <- c(probabilities)
  if (!length(probabilities) ||
      any(!is.finite(probabilities)) ||
      any(probabilities <= 0 | probabilities >= 1))
    stop("`probabilities` must contain values strictly between 0 and 1",
         call. = FALSE)

  if (!is.null(distance_per_map_unit))
  {
    if (!is.numeric(distance_per_map_unit) ||
        length(distance_per_map_unit) != 1L ||
        !is.finite(distance_per_map_unit) ||
        distance_per_map_unit <= 0)
      stop("`distance_per_map_unit` must be one finite positive number",
           call. = FALSE)
    if (is.null(distance_unit))
      distance_unit <- "distance"
  }

  sigma <- theta[sigma_names]
  out <- data.frame(
    covariate = info$scale_vars,
    sigma = unname(sigma),
    sigma_lower = unname(info$lower[info$scale_vars]),
    sigma_upper = unname(info$upper[info$scale_vars]),
    sigma_internal = unname(sigma / info$conversion[info$scale_vars]),
    sigma_conversion = unname(info$conversion[info$scale_vars]),
    sigma_conversion_mode = rep(info$conversion_mode, length(sigma_names)),
    native_unit = rep(if (isTRUE(info$is_lonlat)) "degrees" else "map_units",
                      length(sigma_names)),
    sigma_cells_x = unname(sigma / info$resolution[1]),
    sigma_cells_y = unname(sigma / info$resolution[2]),
    stringsAsFactors = FALSE
  )

  for (prob in probabilities)
  {
    label <- .gaussian_scale_probability_label(prob)
    out[[paste0("axis_", label)]] <- qnorm((1 + prob) / 2) * out$sigma
    out[[paste0("radial_", label)]] <- sqrt(-2 * log(1 - prob)) * out$sigma
  }

  if (!is.null(distance_per_map_unit))
  {
    suffix <- .gaussian_scale_unit_suffix(distance_unit)
    out[[paste0("sigma_", suffix)]] <- out$sigma * distance_per_map_unit
    out[[paste0("sigma_lower_", suffix)]] <- out$sigma_lower * distance_per_map_unit
    out[[paste0("sigma_upper_", suffix)]] <- out$sigma_upper * distance_per_map_unit
    for (prob in probabilities)
    {
      label <- .gaussian_scale_probability_label(prob)
      out[[paste0("axis_", label, "_", suffix)]] <-
        out[[paste0("axis_", label)]] * distance_per_map_unit
      out[[paste0("radial_", label, "_", suffix)]] <-
        out[[paste0("radial_", label)]] * distance_per_map_unit
    }
  }

  # The degrees warning is raised once per session: `native_unit` already
  # labels every row, and repeating it on each call adds no information.
  if (isTRUE(info$is_lonlat) && is.null(distance_per_map_unit) &&
      !isTRUE(.terradish_notice_state$lonlat_sigma))
  {
    .terradish_notice_state$lonlat_sigma <- TRUE
    warning("The retained raster is in longitude/latitude, so sigma is reported in degrees. ",
            "Use a projected raster or provide `distance_per_map_unit` for a descriptive conversion. ",
            "This warning is shown once per session.",
            call. = FALSE)
  }

  out
}
