#' Scalable Density-Based Clustering with VoroClust
#'
#' Fits the VoroClust sphere-cover density-based clustering algorithm
#' (Winovich et al., 2026) to tabular matrices, data frames, or `terra`
#' `SpatRaster` and `SpatVector` objects. For larger-than-memory rasters,
#' specify `sample` to fit the sphere cover on a representative sample and
#' classify the full scene block-by-block through the OpenMP Voronoi k-d tree.
#'
#' @param x Input data (`matrix`, `data.frame`, `terra::SpatRaster`, or
#'   `terra::SpatVector`).
#' @param radius Strictly positive Euclidean sphere radius.
#' @param detail_ceiling Numeric in `[0, 1]` controlling valley separation
#'   during propagation (default `0.85`).
#' @param descent_limit Numeric in `[0, 1]` controlling relative density floor
#'   for border spheres (default `0.15`).
#' @param max_clusters Optional positive integer capping active clusters.
#'   Mutually exclusive with `noise_threshold`.
#' @param noise_threshold Optional numeric in `[0, 1]` flagging the smallest
#'   clusters up to this cumulative fraction as noise. Mutually exclusive with
#'   `max_clusters`.
#' @param scale Feature scaling applied prior to clustering: `none`,
#'   `zscore` (mean / SD), `minmax` (min / range), `iqr` (median / IQR),
#'   or `mad` (median / Gaussian-consistent MAD, `1.4826 * median(|x - med|)`).
#' @param sample For `SpatRaster`, optional out-of-core sample size (positive
#'   integer cell count `>= 1` or fraction in `(0, 1)`). When non-`NULL`,
#'   VoroClust fits on the sample and streams the full raster through Voronoi
#'   prediction.
#' @param sample_method For sampled `SpatRaster` mode, `regular` (default) or
#'   `random`.
#' @param scale_scope For sampled `SpatRaster` mode when `scale != "none`,
#'   `auto` (default: uses exact out-of-core `global` statistics for
#'   `zscore`/`minmax` and `sample` statistics for `iqr`/`mad`),
#'   `global` (exact out-of-core; supported only for `zscore` and
#'   `minmax`), or `sample` (computed from the drawn complete-case sample).
#' @param max_dist For sampled `SpatRaster` mode, optional Euclidean distance
#'   cutoff (in scaled feature space) beyond which pixels are assigned the noise
#'   label (or `NA` if `noise_as_na = TRUE`).
#' @param return_distance For sampled `SpatRaster` mode, if `TRUE`, returns a
#'   2-layer `SpatRaster` with nearest-sphere Euclidean distance as layer 2.
#' @param dist_layer_name Layer name for the distance band when
#'   `return_distance = TRUE` (default `voronoi_dist`).
#' @param chunk_rows Optional positive integer overriding block row count during
#'   streamed `SpatRaster` prediction.
#' @param seed Optional positive integer RNG seed. If `NULL`, draws from R's
#'   active RNG stream (honoring `set.seed()`).
#' @param threads Integer thread count (`1L` serial; `<= 0L` all OpenMP cores).
#' @param use_data_tree `auto` (`D <= 100`), `yes` / `TRUE`, or `no` /
#'   `FALSE`.
#' @param zero_based Logical; `FALSE` (default) uses 1-based contiguous cluster
#'   IDs (`1..K`) and `0L` for noise while inheriting input `NA`s as
#'   `NA_integer_`.
#' @param noise_as_na Logical; for `SpatRaster` and `SpatVector`, converts noise
#'   assignments (`0L` or `-1L`) to `NA_integer_` in the geospatial output.
#' @param layer_name For `SpatRaster`, output layer and RAT category column
#'   name (default `cluster`).
#' @param filename For `SpatRaster`, optional output file path for GeoTIFF or
#'   other GDAL-supported raster formats.
#' @param overwrite Logical; overwrite existing `filename` if `TRUE`.
#' @param wopt Optional list of GDAL/terra writing options.
#' @param max_mem_fraction For `SpatRaster`, maximum fraction of available RAM
#'   allowed for fitting (default `0.75`).
#' @param vars For `SpatVector`, character vector of numeric attribute columns
#'   to cluster on (`NULL` uses all numeric/integer columns).
#' @param col_name For `SpatVector`, attribute column name added to the output
#'   vector (default `cluster`).
#' @param return_model Logical; for `SpatRaster` / `SpatVector`, if `TRUE`
#'   returns a list containing both the geospatial output and the fitted
#'   `voroclust_model`.
#' @param verbose Logical; print C++ stage timings.
#' @param ... Additional arguments passed to S3 methods.
#'
#' @return A `voroclust_model` for `matrix`/`data.frame`; a categorical
#'   `terra::SpatRaster` (or `list(clusters = ..., model = ...)`) for
#'   `SpatRaster`; a `terra::SpatVector` (or `list(vectors = ..., model = ...)`)
#'   for `SpatVector`.
#' @export
voroclust <- function(x, ...) {
  UseMethod("voroclust")
}

#' @rdname voroclust
#' @export
voroclust.matrix <- function(
    x,
    radius,
    detail_ceiling = 0.85,
    descent_limit = 0.15,
    max_clusters = NULL,
    noise_threshold = NULL,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    threads = 1L,
    use_data_tree = "auto",
    zero_based = FALSE,
    verbose = FALSE,
    ...) {
  cover <- voroclust_cover.matrix(
    x = x,
    radius = radius,
    scale = scale,
    seed = seed,
    threads = threads,
    use_data_tree = use_data_tree,
    verbose = verbose
  )

  voroclust_propagate(
    cover = cover,
    detail_ceiling = detail_ceiling,
    descent_limit = descent_limit,
    max_clusters = max_clusters,
    noise_threshold = noise_threshold,
    zero_based = zero_based
  )
}

#' @rdname voroclust
#' @export
voroclust.data.frame <- function(
    x,
    radius,
    detail_ceiling = 0.85,
    descent_limit = 0.15,
    max_clusters = NULL,
    noise_threshold = NULL,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    threads = 1L,
    use_data_tree = "auto",
    zero_based = FALSE,
    verbose = FALSE,
    ...) {
  voroclust.matrix(
    x = coerce_feature_matrix(x),
    radius = radius,
    detail_ceiling = detail_ceiling,
    descent_limit = descent_limit,
    max_clusters = max_clusters,
    noise_threshold = noise_threshold,
    scale = scale,
    seed = seed,
    threads = threads,
    use_data_tree = use_data_tree,
    zero_based = zero_based,
    verbose = verbose,
    ...
  )
}

#' @rdname voroclust
#' @export
voroclust.SpatRaster <- function(
    x,
    radius,
    detail_ceiling = 0.85,
    descent_limit = 0.15,
    max_clusters = NULL,
    noise_threshold = NULL,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    sample = NULL,
    sample_method = c("regular", "random"),
    scale_scope = c("auto", "global", "sample"),
    max_dist = NULL,
    return_distance = FALSE,
    dist_layer_name = "voronoi_dist",
    chunk_rows = NULL,
    seed = NULL,
    threads = 1L,
    use_data_tree = "auto",
    zero_based = FALSE,
    noise_as_na = FALSE,
    layer_name = "cluster",
    filename = "",
    overwrite = FALSE,
    wopt = list(),
    max_mem_fraction = 0.75,
    return_model = FALSE,
    verbose = FALSE,
    ...) {
  cover <- voroclust_cover.SpatRaster(
    x = x,
    radius = radius,
    scale = scale,
    sample = sample,
    sample_method = sample_method,
    scale_scope = scale_scope,
    seed = seed,
    threads = threads,
    use_data_tree = use_data_tree,
    max_mem_fraction = max_mem_fraction,
    verbose = verbose
  )

  model <- voroclust_propagate(
    cover = cover,
    detail_ceiling = detail_ceiling,
    descent_limit = descent_limit,
    max_clusters = max_clusters,
    noise_threshold = noise_threshold,
    zero_based = zero_based
  )

  if (is.null(sample)) {
    if (!is.null(max_dist) || isTRUE(return_distance)) {
      warning(
        "'max_dist' and 'return_distance' are only applied during out-of-sample prediction ",
        "(set 'sample' or call predict(model, raster, ...)).",
        call. = FALSE
      )
    }

    r_out <- as_spatraster.voroclust_model(
      x = model,
      noise_as_na = noise_as_na,
      layer_name = layer_name,
      filename = filename,
      overwrite = overwrite,
      wopt = wopt
    )
  } else {
    r_out <- predict.voroclust_model(
      object = model,
      newdata = x,
      max_dist = max_dist,
      return_distance = return_distance,
      threads = threads,
      noise_as_na = noise_as_na,
      layer_name = layer_name,
      dist_layer_name = dist_layer_name,
      filename = filename,
      overwrite = overwrite,
      wopt = wopt,
      chunk_rows = chunk_rows
    )
  }

  if (isTRUE(return_model)) {
    return(list(clusters = r_out, model = model))
  }
  r_out
}

#' @rdname voroclust
#' @export
voroclust.SpatVector <- function(
    x,
    radius,
    vars = NULL,
    detail_ceiling = 0.85,
    descent_limit = 0.15,
    max_clusters = NULL,
    noise_threshold = NULL,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    threads = 1L,
    use_data_tree = "auto",
    zero_based = FALSE,
    noise_as_na = FALSE,
    col_name = "cluster",
    return_model = FALSE,
    verbose = FALSE,
    ...) {
  cover <- voroclust_cover.SpatVector(
    x = x,
    radius = radius,
    vars = vars,
    scale = scale,
    seed = seed,
    threads = threads,
    use_data_tree = use_data_tree,
    verbose = verbose
  )

  model <- voroclust_propagate(
    cover = cover,
    detail_ceiling = detail_ceiling,
    descent_limit = descent_limit,
    max_clusters = max_clusters,
    noise_threshold = noise_threshold,
    zero_based = zero_based
  )

  vals <- as.integer(model$labels)
  if (isTRUE(noise_as_na)) {
    vals[!is.na(vals) & vals == model$noise_label] <- NA_integer_
  }

  v_out <- terra::deepcopy(x)
  v_out[[col_name]] <- vals

  if (isTRUE(return_model)) {
    return(list(vectors = v_out, model = model))
  }
  v_out
}
