.as_spatraster <- function(covariates)
{
  if (inherits(covariates, "SpatRaster"))
  {
    # A SpatRaster read back with readRDS(), such as the stack of a saved
    # graph, has lost its data in the new session.
    if (inherits(tryCatch(terra::nlyr(covariates), error = identity), "error"))
      stop("This raster is no longer valid because terra rasters do not survive ",
           "saveRDS(). Rebuild the graph with conductance_surface() in this session.",
           call. = FALSE)
    return(covariates)
  }
  if (inherits(covariates, "PackedSpatRaster"))
    return(unwrap(covariates))
  if (inherits(covariates, c("Raster", "RasterStack", "RasterBrick", "RasterLayer")))
    return(rast(covariates))
  stop("'covariates' must be a terra SpatRaster")
}

.coords_matrix <- function(coords, template)
{
  if (inherits(coords, "PackedSpatVector")) coords <- unwrap(coords)
  if (inherits(coords, "SpatVector"))
  {
    if (terra::geomtype(coords) != "points")
      stop("Focal coordinates must be points.", call. = FALSE)
    point_crs <- nzchar(terra::crs(coords))
    raster_crs <- nzchar(terra::crs(template))
    if (point_crs && raster_crs && !isTRUE(terra::same.crs(coords, template)))
      stop("Focal points and rasters have different coordinate reference systems. ",
           "Project the points to the raster CRS.", call. = FALSE)
    # With one side unlabeled the match cannot be checked, only assumed.
    if (xor(point_crs, raster_crs))
      warning(if (point_crs) "The rasters" else "The focal points",
              " have no coordinate reference system, so terradish cannot check that ",
              "points and rasters use the same one.", call. = FALSE)
    xy <- terra::crds(coords)
    if (nrow(xy) != length(coords))
      stop("Each focal feature must supply exactly one point.", call. = FALSE)
  }
  else if (is.matrix(coords) || is.data.frame(coords))
  {
    if (ncol(coords) < 2L)
      stop("Focal coordinates must provide two columns.", call. = FALSE)
    columns <- if (is.data.frame(coords) && all(c("x", "y") %in% names(coords)))
      c("x", "y") else 1:2
    xy <- as.matrix(coords[, columns, drop = FALSE])
    if (is.data.frame(coords) && .row_names_info(coords, 1L) < 0L)
      rownames(xy) <- NULL
  }
  else
    stop("Focal coordinates must be a SpatVector, matrix, or data frame.", call. = FALSE)

  if (!nrow(xy) || !is.numeric(xy) || any(!is.finite(xy)))
    stop("Focal coordinates must contain finite numeric x and y values.", call. = FALSE)
  xy
}

.factor_levels <- function(x)
{
  lev <- levels(x)[[1L]]
  list(ids = lev[[1L]], labels = lev[[2L]])
}

.raster_layer_names <- function(x)
{
  nms <- names(x)
  if (!length(nms) || anyNA(nms) || any(!nzchar(nms)) || anyDuplicated(nms))
    stop("Raster layers must have unique, nonempty names.", call. = FALSE)
  nms
}

.raster_factors <- function(x)
{
  vapply(seq_len(nlyr(x)), function(i) isTRUE(is.factor(x[[i]])), logical(1))
}

.decode_raster_factors <- function(x, stack, categorical = .raster_factors(stack))
{
  for (i in which(categorical))
  {
    lev <- .factor_levels(stack[[i]])
    idx <- match(x[[i]], lev$ids)
    if (anyNA(idx) || anyNA(lev$labels[idx]) || any(!nzchar(lev$labels[idx])))
      stop("Active cells in raster layer '", names(x)[i],
           "' lack valid category labels.", call. = FALSE)
    x[[i]] <- factor(lev$labels[idx])
  }
  x
}

.reduced_rhs <- function(n_vertices, demes)
{
  stopifnot(n_vertices >= 2L)
  rhs <- matrix(-1 / n_vertices, nrow = n_vertices - 1L, ncol = length(demes))
  keep <- demes < n_vertices
  if (any(keep))
  {
    idx <- cbind(demes[keep], which(keep))
    rhs[idx] <- rhs[idx] + 1
  }
  rhs
}

#' Build the raster graph from covariates and sampling sites
#'
#' Reads spatial covariates and focal-point coordinates and builds a weighted
#' graph suitable for computing conductance-weighted resistance distances.
#' This is the first step of every \code{terradish} workflow.
#'
#' @param covariates A \code{SpatRaster} (or \code{PackedSpatRaster}) whose
#'   layers contain the spatial covariates to be used in the conductance model.
#'   Layer names must match the right-hand side of the formula passed to
#'   \code{\link{terradish}}.  Name the layers first, then scale continuous
#'   layers with \code{\link{scale_covariates}} before calling this function.
#' @param coords Locations of the focal sampling sites, in the same coordinate
#'   reference system as \code{covariates}.  Supported inputs:
#'   \code{terra::SpatVector} of points, a two-column numeric matrix (x in
#'   column 1, y in column 2), or a data frame with columns named \code{x} and
#'   \code{y} (or at least two columns, using the first two).
#' @param site_ids Optional unique site identifiers in the order of
#'   \code{coords}. When omitted, row names of coordinate matrices and data
#'   frames are used if they are unique and are not plain row numbers, such
#'   as those left by subsetting or sorting a data frame. Inputs without
#'   identifiers use positional order. Point vectors with a known CRS must
#'   match the raster. When only the points or only the rasters have a CRS, a
#'   warning says that the match cannot be checked.
#' @param directions Adjacency rule for the graph.  \code{4} connects each
#'   cell to its four horizontal/vertical neighbors (rook adjacency);
#'   \code{8} additionally includes the four diagonal neighbors (queen
#'   adjacency).  \strong{\code{8} is recommended} for landscape genetics:
#'   it allows diagonal movement, produces smoother resistance surfaces, and
#'   is less sensitive to grid orientation artifacts.
#' @param saveStack Logical.  If \code{TRUE} (default), the masked
#'   \code{SpatRaster} is stored inside the returned \code{terradish_graph}
#'   object. Gaussian smoothing and coarse-raster warm starts need the saved
#'   stack. An ordinary surface plot can use retained vertex coordinates when
#'   \code{saveStack = FALSE}. A terra raster does not survive
#'   \code{saveRDS()}, so rebuild a saved graph with
#'   \code{conductance_surface()} before using functions that need its stack.
#' @param crop_buffer Optional nonnegative map-unit buffer to crop
#'   \code{covariates} around the focal coordinates before graph construction.
#'   When supplied, \code{\link{crop_to_focal_buffer}} is called internally.
#'   A scalar applies the same buffer in both x and y directions; a
#'   length-two vector gives \code{c(x_buffer, y_buffer)}.  Units are the
#'   raster's map units (degrees for lon/lat, meters for projected rasters).
#'   See Details.
#'
#' @details
#' \strong{Missing values:} \code{NA} is propagated uniformly across all
#' layers so every cell is either complete or entirely missing.  A warning is
#' issued if some cells are \code{NA} in only a subset of layers, because this
#' indicates that different covariates cover different areas; model comparison
#' across raster stacks with different \code{NA} patterns is problematic since
#' the graph vertices differ.  Always compare models using the same
#' \code{terradish_graph} object.
#'
#' \strong{Disconnected components:} after masking, the graph may contain
#' cells that are isolated from the main component.  The function retains only
#' the largest connected component and warns about the number of pruned cells.
#' The function aborts if any focal site belongs to a disconnected component.
#'
#' \strong{Cropping:} when \code{crop_buffer} is supplied, cropping changes
#' the graph domain.  Always use the same \code{terradish_graph} for all
#' models you intend to compare.  Cropping removes possible movement paths
#' and can inflate resistance. In an unpublished development check on one
#' landscape, resistance increased by 15--23 percent with a two-cell buffer
#' and by 1--2 percent with ten cells. These are case-specific results;
#' refit with several buffer values before interpreting a cropped landscape.
#'
#' \strong{Categorical covariates:} raster layers representing categorical
#' variables must be stored as factor-valued \code{SpatRaster} layers (see
#' \code{\link[terra:is.bool]{as.factor}} and the example below).  Level names
#' come from the layer's active category, the first label column after
#' \code{ID} unless you choose another with \code{\link[terra]{activeCat}}.
#' Factor levels are dummy-coded by \code{\link[stats]{model.matrix}} during
#' model fitting, with one level as the reference.
#'
#' \strong{Directions:} eight-neighbor adjacency is the default and is
#' preferred unless there is a specific reason to restrict movement to the
#' cardinal directions. \code{directions = 4} removes the diagonal edges, so
#' it can overstate resistance (understate connectivity) along diagonal
#' corridors. Each edge has conductance \eqn{c_i + c_j}; diagonal edges
#' receive no additional distance weighting.
#'
#' \strong{Sites sharing a cell:} two or more focal sites that fall in the
#' same raster cell trigger a warning, because their resistance distance is
#' zero. Use a finer raster, or keep one site per cell as in the example.
#'
#' @return An object of class \code{"terradish_graph"} (also inheriting
#'   \code{"radish_graph"}) containing:
#' \describe{
#'   \item{\code{demes}}{Integer indices of cells corresponding to focal sites.}
#'   \item{\code{site_ids}}{The ordered site identifiers from \code{site_ids}
#'     or the coordinate row names, or \code{NULL} for positional input.}
#'   \item{\code{crs}}{The raster coordinate reference system.}
#'   \item{\code{x}}{Data frame of covariate values at non-missing cells.}
#'   \item{\code{adj}}{Edge list (upper-triangular, 0-based).}
#'   \item{\code{edge_pairs}}{Integer matrix of adjacent cell pairs.}
#'   \item{\code{vertex_coordinates}}{xy-coordinate matrix of active cells.}
#'   \item{\code{directions}}{The adjacency rule (4 or 8).}
#'   \item{\code{covariates}}{Names of the covariate columns.}
#'   \item{\code{laplacian}, \code{rhs}, \code{reduced_index},
#'     \code{choleski_templates}, \code{choleski}}{Internal solver state: the
#'     reduced graph Laplacian template, the right-hand sides for the focal
#'     sites, the retained vertex index, and symbolic sparse Cholesky
#'     factorizations. These are reused by the fitting functions and are not
#'     meant to be modified.}
#'   \item{\code{stack}}{The masked \code{SpatRaster} (or \code{NULL} if
#'     \code{saveStack = FALSE}).}
#' }
#'
#' @family graph setup
#'
#' @examples
#' library(terra)
#'
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' coords <- terra::unwrap(melip.coords)
#'
#' # Name the layers first, then scale them.
#' names(covariates) <- c("altitude", "forestcover")
#' covariates <- scale_covariates(covariates)
#'
#' # A few melip sites fall in the same raster cell. Keep one site per cell
#' # (and the matching rows and columns of the genetic matrix).
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' coords <- coords[keep]
#' Fst <- melip.Fst[keep, keep]
#'
#' surface <- conductance_surface(covariates, coords)  # eight neighbors
#' surface$directions
#' nrow(surface$x)       # number of graph vertices (non-missing cells)
#' length(surface$demes) # number of focal sites
#'
#' # For large rasters where sites occupy only part of the map, crop first.
#' surface_cropped <- conductance_surface(covariates, coords,
#'                                        crop_buffer = 0.05)
#'
#' # Categorical covariates must be factor-valued layers (see Details).
#' forestcover <- terra::unwrap(melip.forestcover)
#' forestcover_class <- cut(terra::values(forestcover)[, 1],
#'                          breaks = c(0, 1/6, 1/3, 1))
#' forestcover_cat <- terra::setValues(forestcover,
#'                                     as.integer(forestcover_class))
#' # The label column after ID becomes the active category and names the levels.
#' levels(forestcover_cat) <- data.frame(ID = 1:3,
#'                                       cover = levels(forestcover_class))
#' names(forestcover_cat) <- "forestcover"
#'
#' surface_cat <- conductance_surface(forestcover_cat, coords)
#' levels(surface_cat$x$forestcover)  # the three cover classes
#'
#' @export

conductance_surface <- function(covariates, coords, directions=8, saveStack=TRUE,
                                crop_buffer = NULL, site_ids = NULL)
{
  covariates <- .as_spatraster(covariates)
  stopifnot(directions %in% c(4, 8))

  layer_names <- .raster_layer_names(covariates)
  coords <- .coords_matrix(coords, covariates)
  site_ids <- if (is.null(site_ids))
    .inferred_site_ids(rownames(coords), ignore_row_numbers = TRUE)
  else .check_site_ids(site_ids, nrow(coords), "Focal site identifiers")
  if (!is.null(crop_buffer))
    covariates <- crop_to_focal_buffer(covariates, coords, buffer = crop_buffer)
  if (nlyr(covariates) < 1)
    stop("'covariates' must contain at least one layer")

  # throw a warning if missing cells are not identical across layers
  spdat <- values(covariates, dataframe = FALSE)
  if (any(is.infinite(spdat)))
    stop("Raster layers must contain finite values or NA.", call. = FALSE)
  missing_count <- rowSums(is.na(spdat))
  missing <- missing_count > 0
  if (sum(!missing) < 2L)
    stop("At least two cells must have data in every raster layer.", call. = FALSE)
  disconnected <- rep(FALSE, length(missing))
  if (any(missing_count > 0 & missing_count < ncol(spdat)))
    warning("Missing cells are not identical across rasters; be careful regarding model selection (see ?conductance_surface)")

  # share missing cells across layers and ensure graph is fully connected
  if (any(missing))
  {
    spdat[missing, ] <- NA_real_
    cr <- covariates[[1]]
    values(cr) <- ifelse(missing, NA_real_, 1)
    cr <- patches(cr, directions = directions)
    components <- values(cr, dataframe = FALSE)[,1]
    connected_component <- as.integer(names(which.max(table(components))))
    disconnected <- components != connected_component
    disconnected[is.na(disconnected)] <- FALSE
    if (any(disconnected))
      warning(paste("Pruned", sum(disconnected), "disconnected cells across rasters"))
    missing <- disconnected | missing
    spdat[missing, ] <- NA_real_
    # Masking preserves the category table of each layer.
    mask <- terra::setValues(terra::rast(covariates[[1L]]),
                             ifelse(missing, NA_real_, 1))
    scale_info <- attr(covariates, "terradish_scale", exact = TRUE)
    covariates <- terra::mask(covariates, mask)
    names(covariates) <- layer_names
    attr(covariates, "terradish_scale") <- scale_info
  }

  # get adjacency list
  active_cells <- which(!missing)
  if (length(active_cells) < 2L)
    stop("The connected raster domain must contain at least two cells.", call. = FALSE)
  adj <- adjacent(covariates[[1]], cells = active_cells, directions = directions,
                  pairs = TRUE, include = FALSE)
  adj <- adj[adj[,1] < adj[,2], , drop = FALSE]

  # find cells of demes
  cells <- unmapped_cells <- cellFromXY(covariates[[1]], coords)
  if (any(is.na(unmapped_cells)))
    stop("At least one deme is located outside the raster extent")
  if (anyDuplicated(unmapped_cells))
    warning("Two or more focal sites share a raster cell; use a finer raster or review the site coordinates.",
            call. = FALSE)

  # remove NAs and remap indices of adjacency list to be contiguous
  cell_map <- integer(ncell(covariates[[1]]))
  cell_map[active_cells] <- seq_along(active_cells)
  vertex_coordinates <- xyFromCell(covariates[[1]], active_cells)
  spdat <- spdat[active_cells, , drop = FALSE]
  adj <- cbind(cell_map[adj[,1]], cell_map[adj[,2]])
  adj <- adj[adj[,1] > 0 & adj[,2] > 0, , drop = FALSE]
  cells <- cell_map[cells]

  # check that cells lie on connected portion of raster
  if (any(disconnected[unmapped_cells]))
    stop("At least one focal site lies on a disconnected component removed from the graph; retain a connected landscape containing all focal sites.", call. = FALSE)
  if (any(missing[unmapped_cells]))
    stop("At least one deme is located on a missing cell")

  categorical <- .raster_factors(covariates)
  if (any(categorical))
    warning("Treating covariates \"", paste(layer_names[categorical], collapse = "\", \""),
            "\" as factors.", call. = FALSE)
  spdat <- .decode_raster_factors(as.data.frame(spdat), covariates, categorical)

  # form and factorize Laplacian
  N    <- nrow(spdat)
  edge_pairs <- adj
  storage.mode(edge_pairs) <- "integer"
  Q    <- sparseMatrix(i = adj[,1], j = adj[,2], dims = c(N, N),
                       x = -rep(1, nrow(adj)),
                       use.last.ij = TRUE)
  Q    <- forceSymmetric(Q)
  Qd   <- Diagonal(N, x = -rowSums(Q))
  Qn   <- forceSymmetric((Q + Qd)[seq_len(N - 1L), seq_len(N - 1L), drop = FALSE])
  adj  <- rbind(Q@i, rep(1:Q@Dim[2] - 1, diff(Q@p))) #upper-triangular, 0-based
  LQn  <- Cholesky(Qn, LDL = TRUE) 
  rhs  <- .reduced_rhs(N, cells)

  out <- list("demes"        = cells,
              "site_ids"     = site_ids,
              "crs"          = terra::crs(covariates),
              "x"            = spdat,
              "adj"          = adj,
              "edge_pairs"   = edge_pairs,
              "vertex_coordinates" = vertex_coordinates,
              "directions"   = directions,
              "covariates"   = colnames(spdat), 
              "laplacian"    = Q,
              "rhs"          = rhs,
              "reduced_index" = seq_len(N - 1L),
              "choleski_templates" = list(simplicial_ldl = LQn),
              "choleski"     = LQn,
              "stack"        = if(saveStack) covariates else NULL)
  class(out) <- c("terradish_graph", "radish_graph")
  out
}

#' Predict the fitted conductance surface with intervals
#'
#' Extracts per-cell conductance values and pointwise confidence intervals from
#' a fitted \code{terradish} model, returning either a raster (when the graph
#' stores its stack) or a matrix.
#'
#' @param x A \code{terradish_graph} object returned by
#'   \code{\link{conductance_surface}}.
#' @param fit A fitted model returned by \code{\link{terradish}}.
#' @param quantile Confidence level for the pointwise conductance interval.
#'   The default \code{0.95} gives a 95% interval computed via the delta method
#'   applied to the MLE of \code{theta} and its inverse Hessian. This is the
#'   same quantity that \code{confint()} calls \code{level} and
#'   \code{summary()} calls \code{conf.level}.
#' @param support Optional support constraint for conductance evaluation.
#'   Use \code{"none"} (default) to evaluate the fitted conductance model over
#'   the full graph covariate domain, or \code{"focal"} to clamp selected
#'   covariates to focal-site support.
#' @param support_probs Optional length-2 probability vector used with
#'   \code{support = "focal"} to compute clamping bounds from focal-cell
#'   quantiles. The default \code{c(0, 1)} uses the focal min/max.
#' @param clamp_covariates Optional character vector of covariate names to
#'   clamp when \code{support = "focal"}. Defaults to all numeric covariates in
#'   \code{x$x}.
#' @param ... Additional arguments passed to methods.
#'
#' @details
#' Confidence intervals are computed on the log-conductance scale and then
#' exponentiated, so the point estimate always lies within the interval.  The
#' intervals are asymptotic (delta method) and reflect only uncertainty in the
#' conductance parameters \code{theta}; they do not account for uncertainty in
#' the nuisance parameters \code{phi}.
#'
#' With \code{support = "focal"}, selected covariates are clamped to focal-site
#' support before conductance is evaluated. This constrains prediction to
#' empirical covariate support among \code{x$demes} and can stabilize extreme
#' tails when focal sampling is sparse.
#'
#' A uniform fit (\code{~1}) returns unit conductance and missing interval
#' bounds. The \code{status} attribute explains the absence of estimated
#' coefficients. A no-structure fit raises an informative condition because
#' its conductance parameters are unidentified. Unusable curvature leaves
#' the estimated surface available and records the reason in \code{status}.
#'
#' On a new graph, prediction reuses the fitted log-linear terms, spline knots
#' and centers, or Gaussian smoothing parameters and post-smoothing scaling.
#' It does not estimate new centers or scales on the prediction landscape.
#' If the original inputs were scaled before fitting, use
#' \code{scale_covariates(new_rasters, reference = original_scaled_rasters)}
#' before constructing the new graph. Other conductance factories are not
#' supported for prediction to a new graph.
#'
#' @return
#' If \code{x$stack} is non-\code{NULL} (the default when
#' \code{saveStack = TRUE} in \code{\link{conductance_surface}}), a three-layer
#' \code{terra::SpatRaster} with layer names:
#' \describe{
#'   \item{\code{est}}{Point-estimate conductance at each active cell.}
#'   \item{\code{lower<Q>}}{Lower bound of the \code{quantile*100}\% interval
#'     (e.g. \code{lower95} for the default \code{quantile = 0.95}).}
#'   \item{\code{upper<Q>}}{Upper bound of the interval.}
#' }
#' Otherwise, a numeric matrix with one row per active cell and columns
#' \code{est}, \code{lower<Q>}, and \code{upper<Q>}.
#'
#' Conductance is relative: a common multiplier is absorbed by the measurement
#' model, so compare values among cells of one surface instead of reading
#' them as absolute rates.
#'
#' @seealso \code{\link{terradish}}, \code{\link{conductance_surface}},
#'   \code{\link{plot.terradish}}
#'
#' @family model fitting
#'
#' @examples
#' \donttest{
#' library(terra)
#'
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' coords <- terra::unwrap(melip.coords)
#' names(covariates) <- c("altitude", "forestcover")
#' # Coarsened so the example runs quickly; name layers, then scale.
#' covariates <- scale_covariates(terra::aggregate(covariates, fact = 3,
#'                                                 na.rm = TRUE))
#' # Keep one site per raster cell.
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' Fst <- melip.Fst[keep, keep]
#' surface <- conductance_surface(covariates, coords[keep])
#'
#' fit <- terradish(Fst ~ forestcover + altitude, surface,
#'                  measurement_model = mlpe)
#'
#' cond <- conductance(surface, fit)
#' names(cond)   # "est", "lower95", "upper95"
#' plot(cond)    # relative conductance and its pointwise 95% limits
#'
#' }
#' @export
conductance <- function(x, ...)
{
  UseMethod("conductance")
}

.loglinear_prediction_model <- function(reference, x)
{
  spec <- attr(reference, "prediction_spec", exact = TRUE)
  if (is.null(spec))
    .terradish_unavailable("Conductance prediction", "missing_design",
      "Refit this model to retain its prediction specification.")
  frame <- stats::model.frame(spec$terms, x, xlev = spec$xlevels,
                              na.action = stats::na.fail)
  design <- model.matrix(spec$terms, frame, contrasts.arg = spec$contrasts)
  .loglinear_conductance_from_matrix(
    design[, names(attr(reference, "default")), drop = FALSE])
}

.conductance_graph_impl <- function(x, fit, quantile = 0.95,
                                    support = c("none", "focal"),
                                    support_probs = c(0, 1),
                                    clamp_covariates = NULL,
                                    ...)
{
  support <- match.arg(support)
  .confidence_level(quantile, "quantile")
  stopifnot(inherits(fit, c("terradish", "radish")))
  uniform <- identical(fit$convergence$criterion, "no_conductance_parameters")
  if (!uniform && .no_structure_boundary(fit$fit))
    .terradish_unavailable("Conductance prediction", "unidentified_conductance",
      "Conductance prediction is unavailable because the model found no detectable resistance structure.")

  n <- nrow(x$x)
  V <- .terradish_conductance_vcov(fit)
  status <- attr(V, "status", exact = TRUE)
  if (!length(coef(fit)))
  {
    if (!uniform)
      .terradish_unavailable("Conductance prediction", "missing_coefficients",
        "The fit lacks conductance coefficients and does not declare a uniform model.")
    out <- cbind(est = rep(1, n), lower = NA_real_, upper = NA_real_)
  }
  else
  {
    .terradish_require_submodels(fit, "Conductance prediction")
    graph_eval <- .clamp_graph_covariates(x, support, support_probs, clamp_covariates)
    reference <- fit$submodels$f_internal
    factory <- fit$submodels$f_factory
    fitted_graph <- !is.null(fit$comparison$graph) &&
      identical(fit$comparison$graph, .graph_fingerprint(x))
    same_graph <- support == "none" && fitted_graph
    if (same_graph)
      model <- fit$submodels$f
    else
    {
      if (!is.function(factory))
        .terradish_unavailable("Conductance prediction", "missing_factory",
          "This fit lacks a reusable conductance-model factory for projection. Refit with the current package.")
      if (isTRUE(attr(reference, "gaussian_scale", exact = TRUE)))
      {
        if (is.null(graph_eval$stack))
          .terradish_unavailable("Conductance prediction", "missing_raster",
            "Gaussian prediction to a new graph requires its retained raster stack.")
        if (support == "focal")
        {
          cells <- cellFromXY(graph_eval$stack, graph_eval$vertex_coordinates)
          vars <- attr(reference, "gaussian_scale_plot_context")$vars
          for (nm in vars)
          {
            layer <- graph_eval$stack[[nm]]
            vals <- values(layer, dataframe = FALSE)[, 1L]
            vals[cells] <- graph_eval$x[[nm]]
            graph_eval$stack[[nm]] <- terra::setValues(layer, vals)
          }
        }
        rebuild <- attr(factory, "predict_for_surface", exact = TRUE)
        if (!is.function(rebuild))
          .terradish_unavailable("Conductance prediction", "missing_design",
            "Refit this Gaussian model to retain its prediction specification.")
        inner <- rebuild(fit$formula, graph_eval, reference)
      }
      else if (isTRUE(attr(reference, "smooth_loglinear", exact = TRUE)))
        inner <- attr(reference, "plot_factory")(fit$formula, graph_eval$x)
      else if (identical(factory, loglinear_conductance))
        inner <- .loglinear_prediction_model(reference, graph_eval$x)
      else
        .terradish_unavailable("Conductance prediction", "unsupported_factory",
          if (fitted_graph)
            paste("Focal support limits reevaluate the model on clamped covariates, which",
                  "needs a log-linear, spline, or Gaussian conductance factory.",
                  "Use support = 'none' with this factory.")
          else
            "Prediction to a different graph requires a log-linear, spline, or Gaussian conductance factory.")
      model <- .externalize_conductance_model(inner)
    }

    evaluated <- model(coef(fit))
    ci <- if (all(is.finite(V)))
      evaluated$confint(theta = coef(fit), vcov = V, quantile = quantile, scale = "conductance")
    else
      matrix(NA_real_, n, 2L)
    if (all(is.finite(V)) && any(!is.finite(ci)))
    {
      ci[!is.finite(ci)] <- NA_real_
      status <- list(code = "interval_overflow",
                     reason = "Some pointwise conductance bounds could not be represented as finite values.")
    }
    out <- cbind(est = evaluated$conductance, ci)
  }

  pct <- format(100 * quantile, digits = 10L, trim = TRUE, scientific = FALSE)
  colnames(out) <- c("est", paste0(c("lower", "upper"), pct))
  if (!is.null(x$stack))
  {
    template <- terra::rast(.as_spatraster(x$stack)[[1L]])
    cells <- if (!is.null(x$vertex_coordinates))
      cellFromXY(template, x$vertex_coordinates)
    else
      which(!is.na(values(.as_spatraster(x$stack)[[1L]])[, 1L]))
    if (length(cells) != n || anyNA(cells) || anyDuplicated(cells))
      .terradish_unavailable("Conductance prediction", "missing_geometry",
        "The graph does not retain an unambiguous raster cell for each vertex.")
    layers <- lapply(seq_len(ncol(out)), function(i) {
      vals <- rep(NA_real_, ncell(template))
      vals[cells] <- out[, i]
      terra::setValues(template, vals)
    })
    nm <- colnames(out)
    out <- do.call(c, layers)
    names(out) <- nm
  }
  attr(out, "status") <- status
  out
}

#' @rdname conductance
#' @method conductance terradish_graph
#' @export
conductance.terradish_graph <- function(x, fit, quantile = 0.95,
                                        support = c("none", "focal"),
                                        support_probs = c(0, 1),
                                        clamp_covariates = NULL,
                                        ...)
{
  .conductance_graph_impl(x = x, fit = fit, quantile = quantile,
                          support = support,
                          support_probs = support_probs,
                          clamp_covariates = clamp_covariates,
                          ...)
}

#' Legacy radish graph conductance method
#'
#' Deprecated S3 method retained so legacy \code{"radish_graph"} objects still
#' dispatch to \code{\link{conductance}}.
#'
#' @param x A legacy \code{radish_graph} object.
#' @param fit A fitted model returned by \code{\link{terradish}}.
#' @param quantile Confidence level for the pointwise conductance interval.
#' @param support Optional support constraint for conductance evaluation.
#' @param support_probs Optional length-2 probability vector used with
#'   \code{support = "focal"} to compute clamping bounds from focal-cell
#'   quantiles.
#' @param clamp_covariates Optional character vector of covariate names to
#'   clamp when \code{support = "focal"}.
#' @param ... Additional arguments passed to methods.
#' @name legacy_radish_graph_methods
#' @seealso \code{\link{radish_compatibility}}
#' @inherit conductance.terradish_graph return
#' @keywords internal
NULL

#' @rdname legacy_radish_graph_methods
#' @method conductance radish_graph
#' @export
conductance.radish_graph <- function(x, fit, quantile = 0.95,
                                     support = c("none", "focal"),
                                     support_probs = c(0, 1),
                                     clamp_covariates = NULL,
                                     ...)
{
  .conductance_graph_impl(x = x, fit = fit, quantile = quantile,
                          support = support,
                          support_probs = support_probs,
                          clamp_covariates = clamp_covariates,
                          ...)
}

#for validation and debugging, generate a simple 1D lattice
Lattice1D <- function(spdat, coords, fn)
{
  stopifnot(all(!is.na(spdat)))
  coords_mat <- .coords_matrix(coords, NULL)
  stopifnot(all(coords_mat >= 0 & coords_mat <= 1))

  rl <- rast(nrows = 1, ncols = nrow(spdat), nlyrs = ncol(spdat),
             xmin = 0, xmax = 1, ymin = 0, ymax = 1)
  values(rl) <- spdat
  names(rl) <- paste0("var", seq_len(ncol(spdat)))

  conductance_surface(rl, coords_mat)
}
