#' Build a VoroClust Sphere Cover and Connectivity Graph (Stages 1-3)
#'
#' Constructs the balanced k-d tree (when enabled), maximal sphere cover of
#' radius `radius`, interior point counts, and sphere overlap graph. Because
#' sphere cover generation depends only on `radius` and `seed`, the returned
#' `voroclust_cover` object can be reused across rapid calls to
#'  [voroclust_propagate()] to tune `detail_ceiling`, `descent_limit`,
#' `max_clusters`, and `noise_threshold`.
#'
#' @param x Input data: a numeric `matrix`, `data.frame`, `terra::SpatRaster`,
#'   or `terra::SpatVector`. Rows/cells containing `NA`, `NaN`, or `Inf` are
#'   excluded during clustering and preserved as `NA_integer_` in output labels.
#' @param radius Strictly positive Euclidean sphere radius.
#' @param scale Feature scaling method applied prior to clustering: none,
#'   zscore (mean / SD), minmax (min / range), iqr (median / IQR),
#'   or mad (median / Gaussian-consistent MAD, `1.4826 * median(|x - med|)`).
#' @param seed Optional positive integer RNG seed. When `NULL`, a seed is drawn
#'   from R's active RNG stream so standard `set.seed()`guarantees
#'   reproducibility.
#' @param threads Number of threads for parallel execution (`1L` for serial;
#'   `<= 0L` uses all detected OpenMP cores).
#' @param use_data_tree Controls whether the k-d tree is used for interior
#'   point counting: auto (uses k-d tree when `D <= 100`), yes / `TRUE`,
#'   or no / `FALSE`.
#' @param tree_file Optional path to a precomputed VoroClust binary k-d tree
#'   (`.bin`).
#' @param spheres_file Optional path to a precomputed VoroClust binary sphere
#'   cover (`.bin`).
#' @param verbose Logical; if `TRUE`, prints stage timings from C++.
#' @param sample For `SpatRaster` inputs, optional sample size (positive integer
#'   count `>= 1` or fraction in `(0, 1)`) drawn out-of-core via [terra::spatSample()].
#'   When `NULL` (default), all raster cells are processed in memory.
#' @param sample_method For sampled `SpatRaster` inputs, sampling design passed
#'   to  [terra::spatSample()]: regular (default) or random.
#' @param scale_scope For sampled `SpatRaster` inputs when `scale != "none"`,
#'   controls where scaling parameters are estimated: auto (default: uses
#'   exact out-of-core global statistics for zscore/minmax and
#'   sample statistics for iqr/mad), global (exact out-of-core
#'   via [terra::global()] or  [terra::minmax()]; supported only
#'   for zscore and minmax), or sample (computed from the drawn complete-case sample).
#' @param max_mem_fraction For `SpatRaster` inputs, maximum fraction of
#'   available RAM allowed for fitting (default `0.75`).
#' @param vars For `SpatVector` inputs, character vector of attribute column
#'   names to cluster on. When `NULL` (default), all numeric/integer columns are
#'   used.
#' @param ... Additional arguments passed to S3 methods.
#'
#' @return An S3 object of class voroclust_cover.
#' @export
voroclust_cover <- function(x, ...) {
  UseMethod("voroclust_cover")
}

#' @rdname voroclust_cover
#' @export
voroclust_cover.matrix <- function(
    x,
    radius,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    threads = 1L,
    use_data_tree = "auto",
    tree_file = "",
    spheres_file = "",
    verbose = FALSE,
    ...) {
  build_cover_from_matrix(
    mat = coerce_feature_matrix(x),
    radius = radius,
    scale = scale,
    seed = seed,
    threads = threads,
    use_data_tree = use_data_tree,
    tree_file = tree_file,
    spheres_file = spheres_file,
    verbose = verbose,
    spatial_meta = NULL
  )
}

#' @rdname voroclust_cover
#' @export
voroclust_cover.data.frame <- function(
    x,
    radius,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    threads = 1L,
    use_data_tree = "auto",
    tree_file = "",
    spheres_file = "",
    verbose = FALSE,
    ...) {
  build_cover_from_matrix(
    mat = coerce_feature_matrix(x),
    radius = radius,
    scale = scale,
    seed = seed,
    threads = threads,
    use_data_tree = use_data_tree,
    tree_file = tree_file,
    spheres_file = spheres_file,
    verbose = verbose,
    spatial_meta = NULL
  )
}

#' @rdname voroclust_cover
#' @export
voroclust_cover.SpatRaster <- function(
    x,
    radius,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    sample = NULL,
    sample_method = c("regular", "random"),
    scale_scope = c("auto", "global", "sample"),
    seed = NULL,
    threads = 1L,
    use_data_tree = "auto",
    tree_file = "",
    spheres_file = "",
    max_mem_fraction = 0.75,
    verbose = FALSE,
    ...) {
  if (terra::nlyr(x) < 1L || terra::ncell(x) < 1L) {
    stop("Input SpatRaster must have at least 1 layer and 1 cell.", call. = FALSE)
  }

  scale <- match.arg(scale)
  sample_method <- match.arg(sample_method)
  scale_scope <- match.arg(scale_scope)

  if (is.null(sample)) {
    check_raster_memory_budget(
      x = x,
      use_data_tree = use_data_tree,
      max_mem_fraction = max_mem_fraction
    )

    mat <- terra::values(x, mat = TRUE)
    if (storage.mode(mat) != "double") {
      storage.mode(mat) <- "double"
    }

    scaling <- NULL
    meta <- extract_raster_spatial_meta(x, cell_indices = NULL)
    extra_params <- list(sample = NULL, sample_method = NULL, scale_scope = NULL)
  } else {
    resolved_scope <- resolve_raster_scale_scope(scale = scale, scale_scope = scale_scope)
    n_target <- resolve_sample_size(sample, terra::ncell(x))
    check_memory_budget(
      n_obs = n_target,
      n_dim = terra::nlyr(x),
      use_data_tree = use_data_tree,
      max_mem_fraction = max_mem_fraction
    )

    scaling <- if (scale != "none" && resolved_scope == "global") {
      compute_scale_params_raster(x, scale = scale)
    } else {
      NULL
    }

    samp <- sample_raster_cells(
      x = x,
      sample = sample,
      method = sample_method,
      seed = seed
    )
    mat <- samp$mat
    meta <- extract_raster_spatial_meta(x, cell_indices = samp$cell_indices)
    extra_params <- list(
      sample = nrow(mat),
      sample_method = sample_method,
      scale_scope = if (scale == "none") NULL else resolved_scope
    )
  }

  cov <- build_cover_from_matrix(
    mat = mat,
    radius = radius,
    scale = scale,
    seed = seed,
    threads = threads,
    use_data_tree = use_data_tree,
    tree_file = tree_file,
    spheres_file = spheres_file,
    verbose = verbose,
    scaling = scaling,
    spatial_meta = meta
  )

  cov$params <- c(cov$params, extra_params)
  cov
}

#' @rdname voroclust_cover
#' @export
voroclust_cover.SpatVector <- function(
    x,
    radius,
    vars = NULL,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    threads = 1L,
    use_data_tree = "auto",
    tree_file = "",
    spheres_file = "",
    verbose = FALSE,
    ...) {
  sel <- select_spatvector_vars(x, vars = vars)
  meta <- extract_vector_spatial_meta(x, vars = sel$vars)

  build_cover_from_matrix(
    mat = sel$mat,
    radius = radius,
    scale = scale,
    seed = seed,
    threads = threads,
    use_data_tree = use_data_tree,
    tree_file = tree_file,
    spheres_file = spheres_file,
    verbose = verbose,
    spatial_meta = meta
  )
}

#' @keywords internal
build_cover_from_matrix <- function(
    mat,
    radius,
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    seed = NULL,
    threads = 1L,
    use_data_tree = "auto",
    tree_file = "",
    spheres_file = "",
    verbose = FALSE,
    scaling = NULL,
    spatial_meta = NULL) {
  radius <- validate_radius(radius)
  scale <- match.arg(scale)
  seed_int <- resolve_seed(seed)
  threads_int <- validate_threads(threads)
  tree_mode <- resolve_tree_mode(use_data_tree)

  if (is.null(scaling)) {
    scaling <- compute_scale_params_matrix(mat, scale = scale)
  }

  res <- voroclust_build_cover_cpp(
    x = mat,
    center = scaling$center,
    scale = scaling$scale,
    radius = radius,
    seed = seed_int,
    num_threads = threads_int,
    tree_mode = tree_mode,
    tree_input_file = as.character(tree_file)[1L],
    spheres_input_file = as.character(spheres_file)[1L],
    verbose = isTRUE(verbose)
  )

  structure(
    list(
      xptr = res$xptr,
      n_obs = as.integer(res$n_obs),
      n_valid = as.integer(res$n_valid),
      n_dim = as.integer(res$n_dim),
      n_spheres = as.integer(res$n_spheres),
      feature_names = colnames(mat),
      scaling = scaling,
      spatial_meta = spatial_meta,
      params = list(
        radius = radius,
        seed = seed_int,
        threads = threads_int,
        use_data_tree = use_data_tree
      )
    ),
    class = "voroclust_cover"
  )
}

#' Propagate Density-Peak Clusters on a VoroClust Sphere Cover (Stages 4-5)
#'
#' Runs density-peak propagation and Voronoi labeling on a precomputed
#' `voroclust_cover` object without recomputing the k-d tree or sphere cover.
#'
#' @param cover A voroclust_cover object created by [voroclust_cover()].
#' @param detail_ceiling Numeric in `[0, 1]` controlling valley detection
#'   during cluster propagation (default `0.85`).
#' @param descent_limit Numeric in `[0, 1]` controlling minimum relative density
#'   before disabling border spheres (default `0.15`).
#' @param max_clusters Optional positive integer capping the maximum number of
#'   active clusters. Mutually exclusive with `noise_threshold`.
#' @param noise_threshold Optional numeric in `[0, 1]` specifying the cumulative
#'   fraction of points in the smallest clusters labeled as noise. Mutually
#'   exclusive with `max_clusters`.
#' @param zero_based Logical; if `FALSE` (default), active clusters are
#'   contiguous 1-based integers (`1..K`) ordered by descending cluster size and
#'   noise is `0L`. If `TRUE`, raw upstream C++ labels (`0..K-1`, `-1L` noise)
#'   are returned. Original missing rows/cells are always `NA_integer_`.
#'
#' @return An S3 object of class voroclust_model.
#' @export
voroclust_propagate <- function(
    cover,
    detail_ceiling = 0.85,
    descent_limit = 0.15,
    max_clusters = NULL,
    noise_threshold = NULL,
    zero_based = FALSE) {
  if (!inherits(cover, "voroclust_cover")) {
    stop("'cover' must be a 'voroclust_cover' object created by voroclust_cover().", call. = FALSE)
  }

  p <- validate_propagation_params(detail_ceiling, descent_limit, max_clusters, noise_threshold)

  res <- voroclust_propagate_cpp(
    cover_xptr = cover$xptr,
    detail_ceiling = p$detail_ceiling,
    descent_limit = p$descent_limit,
    post_mode = p$post_mode,
    max_clusters = p$max_clusters,
    noise_threshold = p$noise_threshold,
    zero_based = isTRUE(zero_based)
  )

  assemble_voroclust_model(
    res = res,
    cover = cover,
    prop_params = p
  )
}

#' Re-Apply Cluster Filtering or Noise Thresholding (Stage 5 Only)
#'
#' Re-labels an existing `voroclust_model` with updated `max_clusters` or
#' `noise_threshold` without recomputing the sphere cover or graph propagation.
#'
#' @param object A voroclust_model object with an active session cover
#'   pointer.
#' @param max_clusters Optional positive integer capping active clusters.
#'   Mutually exclusive with `noise_threshold`.
#' @param noise_threshold Optional numeric in `[0, 1]` noise fraction. Mutually
#'   exclusive with `max_clusters`.
#' @param zero_based Logical; if `FALSE` (default), returns 1-based contiguous
#'   cluster IDs (`1..K`) with `0L` for noise.
#'
#' @return A new voroclust_model S3 object.
#' @export
voroclust_label <- function(
    object,
    max_clusters = NULL,
    noise_threshold = NULL,
    zero_based = object$zero_based) {
  if (!inherits(object, "voroclust_model")) {
    stop("'object' must be a 'voroclust_model' object.", call. = FALSE)
  }
  if (voroclust_xptr_is_null_cpp(object$cover_xptr)) {
    stop("Underlying VoroClust cover pointer is no longer live (e.g., reloaded via readRDS()).", call. = FALSE)
  }

  p <- validate_propagation_params(
    detail_ceiling = object$params$detail_ceiling,
    descent_limit = object$params$descent_limit,
    max_clusters = max_clusters,
    noise_threshold = noise_threshold
  )

  res <- voroclust_relabel_cpp(
    cover_xptr = object$cover_xptr,
    expected_version = object$propagation_version,
    detail_ceiling = p$detail_ceiling,
    descent_limit = p$descent_limit,
    post_mode = p$post_mode,
    max_clusters = p$max_clusters,
    noise_threshold = p$noise_threshold,
    zero_based = isTRUE(zero_based)
  )

  cover_proxy <- list(
    xptr = object$cover_xptr,
    n_obs = object$n_obs,
    n_valid = object$n_valid,
    n_dim = object$n_dim,
    n_spheres = object$n_spheres,
    feature_names = object$feature_names,
    scaling = object$scaling,
    spatial_meta = object$spatial_meta,
    params = object$params
  )

  assemble_voroclust_model(
    res = res,
    cover = cover_proxy,
    prop_params = p
  )
}

#' @keywords internal
assemble_voroclust_model <- function(res, cover, prop_params) {
  params <- cover$params
  params$detail_ceiling <- prop_params$detail_ceiling
  params$descent_limit <- prop_params$descent_limit
  params$max_clusters <- if (prop_params$post_mode == 1L) prop_params$max_clusters else NULL
  params$noise_threshold <- if (prop_params$post_mode == 2L) prop_params$noise_threshold else NULL

  structure(
    list(
      labels = res$labels,
      n_clusters = as.integer(res$n_clusters),
      n_raw_clusters = as.integer(res$n_raw_clusters),
      n_noise = as.integer(res$n_noise),
      n_na = as.integer(res$n_na),
      n_obs = cover$n_obs,
      n_valid = cover$n_valid,
      n_dim = cover$n_dim,
      n_spheres = cover$n_spheres,
      noise_label = as.integer(res$noise_label),
      zero_based = isTRUE(res$zero_based),
      spheres = res$spheres,
      voronoi = res$voronoi,
      scaling = cover$scaling,
      feature_names = cover$feature_names,
      spatial_meta = cover$spatial_meta,
      params = params,
      propagation_version = res$propagation_version,
      cover_xptr = cover$xptr,
      predictor_xptr = res$predictor_xptr
    ),
    class = "voroclust_model"
  )
}
