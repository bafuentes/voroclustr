#' @keywords internal
ensure_predictor_xptr <- function(object) {
  if (!voroclust_xptr_is_null_cpp(object$predictor_xptr)) {
    return(object$predictor_xptr)
  }
  voroclust_create_predictor_cpp(
    centers = object$voronoi$centers,
    labels = object$voronoi$labels,
    noise_label = object$noise_label
  )
}

#' Predict Cluster Membership Using a Fitted VoroClust Model
#'
#' Assigns new observations (`matrix`, `data.frame`, `terra::SpatVector`, or
#' `terra::SpatRaster`) to the cluster of their nearest enabled Voronoi sphere
#' center using the balanced k-d tree. `SpatRaster` inputs are processed
#' out-of-core block-by-block with OpenMP parallelism and optional direct disk
#' writing. Models reloaded across R sessions via [base::readRDS()]
#' reconstruct their C++ k-d tree from the stored Voronoi sphere centers.
#'
#' Compatible with both `predict(model, raster, ...)` (native streamed C++
#' pipeline with raster attribute tables and optional distance layer) and
#' [terra::predict()] (`terra::predict(raster, model, ...)`).
#'
#' @param object A `voroclust_model` object.
#' @param newdata A numeric `matrix`, `data.frame`, `terra::SpatVector`, or
#'   `terra::SpatRaster` containing the same features as the fitted model.
#'   Rows/cells with `NA`, `NaN`, or `Inf` are returned as `NA_integer_`.
#' @param max_dist Optional positive numeric Euclidean distance threshold (in
#'   the model's scaled feature space). Observations farther than `max_dist`
#'   from all enabled sphere centers are assigned the model's noise label (`0L`,
#'   or `-1L` when `zero_based = TRUE`, or `NA` if `noise_as_na = TRUE`).
#' @param return_distance Logical; if `TRUE`, also returns the Euclidean
#'   distance to the nearest enabled sphere center (as a 2nd raster layer for
#'   `SpatRaster`, a column for `SpatVector`, or a list element for tables).
#' @param threads Optional integer thread count (defaults to the fitted model's
#'   `threads`).
#' @param noise_as_na Logical; for geospatial outputs, converts noise labels to
#'   `NA_integer_`.
#' @param layer_name For `SpatRaster`, output cluster layer and RAT column name
#'   (default `cluster`).
#' @param dist_layer_name For `SpatRaster` with `return_distance = TRUE`, name
#'   of the distance layer (default `voronoi_dist`).
#' @param filename For `SpatRaster`, optional output file path for chunked disk
#'   writing.
#' @param overwrite Logical; overwrite existing `filename` if `TRUE`.
#' @param wopt Optional list of GDAL/terra writing options.
#' @param chunk_rows Optional positive integer capping rows processed per chunk
#'   during `SpatRaster` streaming.
#' @param col_name For `SpatVector`, column name for predicted cluster IDs
#'   (default `cluster`).
#' @param dist_col_name For `SpatVector` with `return_distance = TRUE`, column
#'   name for nearest-sphere distances (default `voronoi_dist`).
#' @param ... Additional arguments reserved for S3 method compatibility.
#'
#' @return For `matrix`/`data.frame`: an integer vector of cluster assignments
#'   (or `list(labels = ..., distance = ...)` when `return_distance = TRUE`).
#'   For `SpatVector`: a deep-copied `terra::SpatVector`. For `SpatRaster`: a
#'   1-layer categorical `terra::SpatRaster` (or 2-layer `SpatRaster` when
#'   `return_distance = TRUE`).
#' @export
predict.voroclust_model <- function(
    object,
    newdata,
    max_dist = NULL,
    return_distance = FALSE,
    threads = NULL,
    noise_as_na = FALSE,
    layer_name = "cluster",
    dist_layer_name = "voronoi_dist",
    filename = "",
    overwrite = FALSE,
    wopt = list(),
    chunk_rows = NULL,
    col_name = "cluster",
    dist_col_name = "voronoi_dist",
    ...) {
  if (!inherits(object, "voroclust_model")) {
    stop("'object' must be a 'voroclust_model' object.", call. = FALSE)
  }

  if (is.null(max_dist)) {
    max_dist_val <- -1.0
  } else {
    if (!is.numeric(max_dist) || length(max_dist) != 1L || !is.finite(max_dist) || max_dist < 0) {
      stop("'max_dist' must be NULL or a non-negative finite number.", call. = FALSE)
    }
    max_dist_val <- as.numeric(max_dist)
  }

  threads_int <- if (is.null(threads)) object$params$threads else validate_threads(threads)
  pred_xptr <- ensure_predictor_xptr(object)

  if (inherits(newdata, "SpatRaster")) {
    return(predict_spatraster(
      object = object,
      newdata = newdata,
      pred_xptr = pred_xptr,
      max_dist_val = max_dist_val,
      return_distance = isTRUE(return_distance),
      threads_int = threads_int,
      noise_as_na = isTRUE(noise_as_na),
      layer_name = layer_name,
      dist_layer_name = dist_layer_name,
      filename = filename,
      overwrite = overwrite,
      wopt = wopt,
      chunk_rows = chunk_rows
    ))
  }

  if (inherits(newdata, "SpatVector")) {
    sel <- select_spatvector_vars(newdata, vars = object$feature_names)
    res <- voroclust_predict_matrix_cpp(
      predictor_xptr = pred_xptr,
      newdata = sel$mat,
      center = object$scaling$center,
      scale = object$scaling$scale,
      max_dist = max_dist_val,
      return_distance = isTRUE(return_distance),
      num_threads = threads_int
    )

    vals <- as.integer(res$labels)
    if (isTRUE(noise_as_na)) {
      vals[!is.na(vals) & vals == object$noise_label] <- NA_integer_
    }

    v_out <- terra::deepcopy(newdata)
    v_out[[col_name]] <- vals
    if (isTRUE(return_distance)) {
      v_out[[dist_col_name]] <- res$distance
    }
    return(v_out)
  }

  mat <- coerce_feature_matrix(newdata, expected_names = object$feature_names)

  res <- voroclust_predict_matrix_cpp(
    predictor_xptr = pred_xptr,
    newdata = mat,
    center = object$scaling$center,
    scale = object$scaling$scale,
    max_dist = max_dist_val,
    return_distance = isTRUE(return_distance),
    num_threads = threads_int
  )

  if (isTRUE(return_distance)) {
    return(res)
  }
  res$labels
}
