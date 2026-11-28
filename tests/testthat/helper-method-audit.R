method_audit_fixture <- function() {
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 12,
                    ymin = 0, ymax = 12, crs = "EPSG:32617")
  cells <- c(1, 4, 6, 10, 12, 18, 19, 23, 25, 28, 32, 36)
  pts <- terra::xyFromCell(r, cells)
  rasters <- c(terra::setValues(r, sin(seq_len(36) / 4) + seq_len(36) / 35),
               terra::setValues(r, cos(seq_len(36) / 5)))
  names(rasters) <- c("x", "z")
  graph <- conductance_surface(rasters, pts, directions = 4)
  theta <- c(x = .6, z = -.2)
  tgrid <- matrix(theta, nrow = 1L, dimnames = list(NULL, names(theta)))
  E <- terradish_distance(tgrid, ~x + z, graph, covariance = TRUE)$covariance[, , 1L]
  S <- .8 * E + .1 * diag(length(cells))
  D <- dist_from_cov(S)
  noise <- outer(seq_len(nrow(D)), seq_len(ncol(D)), function(i, j) sin(i + j) / 40)
  D_gaussian <- D + noise
  diag(D_gaussian) <- 0
  list(rasters = rasters, pts = pts, graph = graph, theta = theta,
       tgrid = tgrid, E = E, S = S, D = D, D_gaussian = D_gaussian)
}
