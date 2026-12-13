#' Extract Sphere Cover Metadata
#'
#' Returns a data frame describing each sphere center in the fitted VoroClust
#' cover, including its 1-based index into the original input observations,
#' interior point count, border status (`enabled`), active status, and assigned
#' cluster ID.
#'
#' @param x A `voroclust_model` object.
#' @param ... Additional arguments passed to methods.
#'
#' @return A `data.frame` of sphere metadata.
#' @export
spheres <- function(x, ...) {
  UseMethod("spheres")
}

#' @rdname spheres
#' @export
spheres.voroclust_model <- function(x, ...) {
  x$spheres
}

#' Estimate Candidate Sphere Radii for VoroClust
#'
#' Computes empirical `k`-nearest-neighbor and pairwise Euclidean distance
#' quantiles on a deterministic subsample of valid observations (optionally
#' scaled identically to [voroclust()] to suggest a practical starting range
#' for the `radius` parameter.
#'
#' @param x Input data (`matrix`, `data.frame`, `terra::SpatRaster`, or
#'   `terra::SpatVector`).
#' @param k Positive integer neighbor order used for local neighborhood distance
#'   quantiles (default `10L`). Automatically clamped to `n_sample - 1L` if the
#'   sample is smaller than `k + 1L`.
#' @param sample_size Maximum number of valid observations used to compute
#'   exact pairwise distances (default `2000L`).
#' @param scale Feature scaling method applied prior to distance calculation:
#'   `none`, `zscore` (mean / SD), `minmax` (min / range), `iqr`
#'   (median / IQR), or `mad` (median / Gaussian-consistent MAD,
#'   `1.4826 * median(|x - med|)`).
#' @param sample_method For `SpatRaster` inputs, sampling method passed to
#'    [terra::spatSample()]: `regular` (default) or `random`.
#' @param scale_scope For `SpatRaster` inputs when `scale != "none`, controls
#'   where scaling parameters are estimated: `auto` (default: uses exact
#'   out-of-core `global` statistics for `zscore`/`minmax` and `sample`
#'   statistics for `iqr`/`mad`), `global` (exact out-of-core; supported
#'   only for `zscore` and `minmax`), or `sample` (computed from the drawn
#'   subsample).
#' @param vars For `SpatVector` inputs, character vector of numeric attribute
#'   columns (`NULL` uses all numeric/integer columns).
#' @param seed Optional integer seed for reproducible subsampling without
#'   mutating the caller's global RNG state.
#' @param ... Additional arguments passed to S3 methods.
#'
#' @return An S3 object of class `voroclust_radius_estimate` containing:
#'   \describe{
#'     \item{`candidates`}{Named numeric vector (`fine`, `moderate`, `coarse`)
#'       corresponding to the 50th, 75th, and 90th percentiles of `k`-NN
#'       distances.}
#'     \item{`knn_quantiles`}{Quantiles of `k`-NN distances.}
#'     \item{`pairwise_quantiles`}{Lower/median quantiles of pairwise distances.}
#'     \item{`knn_distances`}{Numeric vector of per-point `k`-NN distances.}
#'     \item{`k`, `n_sample`, `n_dim`, `scale`, `scaling`}{Diagnostic metadata.}
#'   }
#' @export
estimate_radius <- function(x, ...) {
  UseMethod("estimate_radius")
}

#' @rdname estimate_radius
#' @export
estimate_radius.matrix <- function(
    x,
    k = 10L,
    sample_size = 2000L,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    ...) {
  mat <- coerce_feature_matrix(x)
  scale <- match.arg(scale)
  scaling <- compute_scale_params_matrix(mat, scale = scale)
  estimate_radius_from_matrix(
    mat = mat,
    k = k,
    sample_size = sample_size,
    scaling = scaling,
    seed = seed
  )
}

#' @rdname estimate_radius
#' @export
estimate_radius.data.frame <- function(
    x,
    k = 10L,
    sample_size = 2000L,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    ...) {
  estimate_radius.matrix(
    x = coerce_feature_matrix(x),
    k = k,
    sample_size = sample_size,
    scale = scale,
    seed = seed,
    ...
  )
}

#' @rdname estimate_radius
#' @export
estimate_radius.SpatRaster <- function(
    x,
    k = 10L,
    sample_size = 2000L,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    sample_method = c("regular", "random"),
    scale_scope = c("auto", "global", "sample"),
    seed = NULL,
    ...) {
  if (terra::nlyr(x) < 1L || terra::ncell(x) < 1L) {
    stop("Input SpatRaster must have at least 1 layer and 1 cell.", call. = FALSE)
  }

  scale <- match.arg(scale)
  sample_method <- match.arg(sample_method)
  resolved_scope <- resolve_raster_scale_scope(scale = scale, scale_scope = scale_scope)

  if (!is.numeric(sample_size) || length(sample_size) != 1L ||
      !is.finite(sample_size) || sample_size < 2) {
    stop("'sample_size' must be a finite integer >= 2.", call. = FALSE)
  }

  scaling <- if (scale != "none" && resolved_scope == "global") {
    compute_scale_params_raster(x, scale = scale)
  } else {
    NULL
  }

  n_req <- min(as.numeric(terra::ncell(x)), floor(sample_size))
  samp <- sample_raster_cells(x = x, sample = n_req, method = sample_method, seed = seed)
  if (is.null(scaling)) {
    scaling <- compute_scale_params_matrix(samp$mat, scale = scale)
  }

  estimate_radius_from_matrix(
    mat = samp$mat,
    k = k,
    sample_size = sample_size,
    scaling = scaling,
    seed = seed
  )
}

#' @rdname estimate_radius
#' @export
estimate_radius.SpatVector <- function(
    x,
    vars = NULL,
    k = 10L,
    sample_size = 2000L,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    ...) {
  sel <- select_spatvector_vars(x, vars = vars)
  estimate_radius.matrix(
    x = sel$mat,
    k = k,
    sample_size = sample_size,
    scale = scale,
    seed = seed,
    ...
  )
}

#' @keywords internal
estimate_radius_from_matrix <- function(mat, k = 10L, sample_size = 2000L, scaling, seed = NULL) {
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 1) {
    stop("'k' must be a positive integer (>= 1).", call. = FALSE)
  }
  if (!is.numeric(sample_size) || length(sample_size) != 1L ||
      !is.finite(sample_size) || sample_size < 2) {
    stop("'sample_size' must be a finite integer >= 2.", call. = FALSE)
  }

  valid_idx <- which(rowSums(!is.finite(mat)) == 0L)
  n_valid <- length(valid_idx)
  if (n_valid < 2L) {
    stop("At least 2 complete finite observations are required to estimate radius.", call. = FALSE)
  }

  n_sub <- min(n_valid, as.integer(floor(sample_size)))
  if (n_sub < n_valid) {
    pick <- with_local_seed(seed, sample.int(n_valid, size = n_sub, replace = FALSE))
    xs <- mat[valid_idx[pick], , drop = FALSE]
  } else {
    xs <- mat[valid_idx, , drop = FALSE]
  }

  if (length(scaling$center) > 0L) {
    xs <- sweep(xs, 2L, scaling$center, FUN = "-")
    xs <- sweep(xs, 2L, scaling$scale, FUN = "/")
  }

  k_eff <- as.integer(floor(k))
  if (k_eff >= n_sub) {
    k_eff <- n_sub - 1L
    warning(
      sprintf("Requested k (%d) >= sample size (%d); clamping k to %d.",
              as.integer(floor(k)), n_sub, k_eff),
      call. = FALSE
    )
  }

  d_obj <- stats::dist(xs, method = "euclidean")
  d_mat <- as.matrix(d_obj)

  # Self-distance on diagonal is 0, so the k-th nearest other point is index k + 1
  target_rank <- k_eff + 1L
  knn_dist <- numeric(n_sub)
  for (i in seq_len(n_sub)) {
    knn_dist[i] <- sort(d_mat[i, ], partial = target_rank)[target_rank]
  }

  knn_q <- stats::quantile(knn_dist, probs = c(0.10, 0.25, 0.50, 0.75, 0.90, 0.95), names = TRUE)
  pw_q <- stats::quantile(d_obj, probs = c(0.01, 0.05, 0.10, 0.25, 0.50), names = TRUE)

  candidates <- c(
    fine = unname(knn_q["50%"]),
    moderate = unname(knn_q["75%"]),
    coarse = unname(knn_q["90%"])
  )

  if (any(candidates <= 0)) {
    pos_knn <- knn_dist[knn_dist > 0]
    if (length(pos_knn) > 0L) {
      warning(
        "Duplicate feature rows caused zero k-NN distance quantiles; computing candidate radii from positive k-NN distances.",
        call. = FALSE
      )
      candidates[] <- stats::quantile(pos_knn, probs = c(0.50, 0.75, 0.90), names = FALSE)
    } else {
      warning("All sampled observations are identical (zero pairwise distance).", call. = FALSE)
    }
  }

  structure(
    list(
      candidates = candidates,
      knn_quantiles = knn_q,
      pairwise_quantiles = pw_q,
      knn_distances = knn_dist,
      k = k_eff,
      n_sample = as.integer(n_sub),
      n_dim = as.integer(ncol(xs)),
      scale = scaling$method,
      scaling = scaling
    ),
    class = "voroclust_radius_estimate"
  )
}

#' @export
print.voroclust_radius_estimate <- function(x, ...) {
  cat("<voroclust_radius_estimate>\n")
  cat(sprintf("  Sample       : %d observations x %d dimensions (scaling: %s)\n",
              x$n_sample, x$n_dim, x$scale))
  cat(sprintf("  Neighbor k   : %d\n", x$k))
  cat("  Candidate radii:\n")
  cat(sprintf("    fine     (k-NN 50%%) : %.5g\n", x$candidates["fine"]))
  cat(sprintf("    moderate (k-NN 75%%) : %.5g\n", x$candidates["moderate"]))
  cat(sprintf("    coarse   (k-NN 90%%) : %.5g\n", x$candidates["coarse"]))
  cat("  Pairwise distance quantiles:\n")
  print(signif(x$pairwise_quantiles, 4L))
  invisible(x)
}

#' Plot Sorted k-Nearest-Neighbor Distance Curve for Radius Selection
#'
#' Visualizes the sorted `k`-NN distances returned by [estimate_radius()] with
#' horizontal reference lines marking the `fine`, `moderate`, and `coarse`
#' candidate sphere radii.
#'
#' @param x A `voroclust_radius_estimate` object.
#' @param main Plot title.
#' @param xlab X-axis label.
#' @param ylab Y-axis label.
#' @param ... Additional graphical parameters passed to [graphics::plot()].
#'
#' @return Invisibly returns `x`.
#' @export
plot.voroclust_radius_estimate <- function(
    x,
    main = sprintf("VoroClust Radius Diagnostic (%d-NN Distance Curve)", x$k),
    xlab = "Sampled Observations (sorted by k-NN distance)",
    ylab = sprintf("%d-NN Euclidean Distance (%s scale)", x$k, x$scale),
    ...) {
  y <- sort(x$knn_distances)
  graphics::plot(
    seq_along(y), y,
    type = "l",
    lwd = 1.6,
    col = "#1f4e79",
    main = main,
    xlab = xlab,
    ylab = ylab,
    ...
  )
  graphics::grid(col = "gray85", lty = "dotted")

  cols <- c(fine = "#2e8b57", moderate = "#d97706", coarse = "#b91c1c")
  ltys <- c(fine = 2L, moderate = 2L, coarse = 3L)
  for (nm in names(cols)) {
    graphics::abline(h = x$candidates[nm], col = cols[nm], lty = ltys[nm], lwd = 1.4)
  }

  graphics::legend(
    "topleft",
    legend = sprintf("%s = %.4g", names(cols), x$candidates[names(cols)]),
    col = cols,
    lty = ltys,
    lwd = 1.4,
    bty = "n"
  )
  invisible(x)
}

#' @keywords internal
format_spatial_meta_line <- function(meta) {
  if (is.null(meta)) return(NULL)
  if (identical(meta$type, "SpatRaster")) {
    sampled_txt <- if (is.null(meta$cell_indices)) {
      "full scene"
    } else {
      sprintf("sample of %d cells", length(meta$cell_indices))
    }
    return(sprintf("SpatRaster (%d x %d, %d layers; %s)",
                   meta$nrow, meta$ncol, meta$nlyr, sampled_txt))
  }
  if (identical(meta$type, "SpatVector")) {
    return(sprintf("SpatVector (%s, %d features)", meta$geomtype, meta$ngeom))
  }
  NULL
}

#' @export
print.voroclust_cover <- function(x, ...) {
  live <- !voroclust_xptr_is_null_cpp(x$xptr)
  cat("<voroclust_cover>\n")
  sp_line <- format_spatial_meta_line(x$spatial_meta)
  if (!is.null(sp_line)) cat(sprintf("  Spatial      : %s\n", sp_line))
  cat(sprintf("  Observations : %d (%d valid, %d NA/non-finite)\n",
              x$n_obs, x$n_valid, x$n_obs - x$n_valid))
  cat(sprintf("  Dimensions   : %d (scaling: %s)\n", x$n_dim, x$scaling$method))
  cat(sprintf("  Spheres      : %d (radius = %g)\n", x$n_spheres, x$params$radius))
  cat(sprintf("  C++ pointer  : %s\n", if (live) "active" else "null"))
  invisible(x)
}

#' @export
print.voroclust_model <- function(x, ...) {
  cat("<voroclust_model>\n")
  sp_line <- format_spatial_meta_line(x$spatial_meta)
  if (!is.null(sp_line)) cat(sprintf("  Spatial      : %s\n", sp_line))
  cat(sprintf("  Observations : %d (%d valid, %d NA)\n", x$n_obs, x$n_valid, x$n_na))
  cat(sprintf("  Dimensions   : %d (scaling: %s)\n", x$n_dim, x$scaling$method))
  cat(sprintf("  Spheres      : %d (%d enabled Voronoi centers)\n",
              x$n_spheres, nrow(x$voronoi$centers)))
  cat(sprintf("  Clusters     : %d active (of %d raw) | Noise (%d): %d\n",
              x$n_clusters, x$n_raw_clusters, x$noise_label, x$n_noise))
  cat(sprintf("  Params       : radius=%g, detail_ceiling=%g, descent_limit=%g\n",
              x$params$radius, x$params$detail_ceiling, x$params$descent_limit))
  invisible(x)
}

#' @export
summary.voroclust_model <- function(object, ...) {
  tbl <- table(object$labels, useNA = "ifany")
  out <- list(
    n_obs = object$n_obs,
    n_valid = object$n_valid,
    n_na = object$n_na,
    n_dim = object$n_dim,
    n_spheres = object$n_spheres,
    n_voronoi_centers = nrow(object$voronoi$centers),
    n_clusters = object$n_clusters,
    n_raw_clusters = object$n_raw_clusters,
    n_noise = object$n_noise,
    noise_label = object$noise_label,
    zero_based = object$zero_based,
    params = object$params,
    scaling = object$scaling$method,
    spatial = format_spatial_meta_line(object$spatial_meta),
    cluster_sizes = tbl
  )
  class(out) <- "summary.voroclust_model"
  out
}

#' @export
print.summary.voroclust_model <- function(x, ...) {
  cat("VoroClust Model Summary\n")
  cat("-----------------------\n")
  if (!is.null(x$spatial)) cat(sprintf("Spatial      : %s\n", x$spatial))
  cat(sprintf("Observations : %d total (%d valid, %d NA)\n", x$n_obs, x$n_valid, x$n_na))
  cat(sprintf("Features     : %d (scaling: %s)\n", x$n_dim, x$scaling))
  cat(sprintf("Spheres      : %d total (%d Voronoi centers)\n", x$n_spheres, x$n_voronoi_centers))
  cat(sprintf("Clusters     : %d active / %d raw (noise label = %d, zero_based = %s)\n",
              x$n_clusters, x$n_raw_clusters, x$noise_label, x$zero_based))
  cat("\nLabel distribution:\n")
  print(x$cluster_sizes)
  invisible(x)
}
