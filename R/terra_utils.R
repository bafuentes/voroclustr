#' Estimate Peak Memory Footprint for In-Memory VoroClust Execution
#'
#' Computes an approximate peak RAM requirement (in bytes) for running full
#' in-memory VoroClust on `n_obs` observations and `n_dim` features, accounting
#' for the R extraction matrix, row-major C++ data buffer, optional balanced
#' k-d tree, and label/index overhead.
#'
#' @param n_obs Numeric or integer count of observations (or raster cells).
#' @param n_dim Integer number of features (or raster layers).
#' @param use_data_tree `auto` (`n_dim <= 100`), `yes` / `TRUE`, or `no` / `FALSE`.
#'
#' @return Estimated peak memory in bytes (numeric scalar).
#' @export
estimate_voroclust_memory <- function(n_obs, n_dim, use_data_tree = "auto") {
  n_obs <- as.numeric(n_obs)
  n_dim <- as.numeric(n_dim)
  tree_mode <- resolve_tree_mode(use_data_tree)
  uses_tree <- if (tree_mode == -1L) (n_dim <= 100) else (tree_mode == 1L)

  # R matrix (8*N*D) + C++ row-major data (8*N*D) + labels/active_pool (~16*N)
  bytes <- (16.0 * n_obs * n_dim) + (16.0 * n_obs)

  # Balanced k-d tree: duplicated points (8*N*D) + 4 size_t index arrays (32*N)
  if (uses_tree) {
    bytes <- bytes + (8.0 * n_obs * n_dim) + (32.0 * n_obs)
  }

  bytes
}

#' @keywords internal
check_memory_budget <- function(n_obs, n_dim, use_data_tree = "auto", max_mem_fraction = 0.75) {
  if (!is.numeric(max_mem_fraction) || length(max_mem_fraction) != 1L ||
      !is.finite(max_mem_fraction) || max_mem_fraction <= 0 || max_mem_fraction > 1) {
    stop("'max_mem_fraction' must be a finite number in (0, 1].", call. = FALSE)
  }

  est_bytes <- estimate_voroclust_memory(
    n_obs = n_obs,
    n_dim = n_dim,
    use_data_tree = use_data_tree
  )

  free_kb <- tryCatch(terra::free_RAM(), error = function(e) NA_real_)
  if (is.finite(free_kb) && free_kb > 0) {
    budget_bytes <- free_kb * 1024.0 * max_mem_fraction
    if (est_bytes > budget_bytes) {
      stop(
        sprintf(
          paste0(
            "Estimated in-memory VoroClust footprint (%.2f GB) exceeds %.0f%% of available RAM (%.2f GB). ",
            "Reduce raster extent/layers, increase 'max_mem_fraction', or specify 'sample' for out-of-core execution."
          ),
          est_bytes / 1024^3,
          max_mem_fraction * 100,
          budget_bytes / 1024^3
        ),
        call. = FALSE
      )
    }
  }

  invisible(est_bytes)
}

#' @keywords internal
check_raster_memory_budget <- function(x, use_data_tree = "auto", max_mem_fraction = 0.75) {
  check_memory_budget(
    n_obs = terra::ncell(x),
    n_dim = terra::nlyr(x),
    use_data_tree = use_data_tree,
    max_mem_fraction = max_mem_fraction
  )
}

#' @keywords internal
with_local_seed <- function(seed, expr) {
  if (is.null(seed)) {
    return(force(expr))
  }
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit(
    {
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(as.integer(seed))
  force(expr)
}

#' @keywords internal
resolve_raster_scale_scope <- function(
    scale = c("none", "zscore", "minmax", "iqr", "mad"),
    scale_scope = c("auto", "global", "sample")) {
  scale <- match.arg(scale)
  scale_scope <- match.arg(scale_scope)

  if (scale == "none") {
    return("none")
  }

  if (scale %in% c("iqr", "mad")) {
    if (scale_scope == "global") {
      stop(
        "scale_scope = 'global' is only supported for exact out-of-core scalers ('zscore', 'minmax'). ",
        "For scale = '", scale, "', use scale_scope = 'sample' (or 'auto').",
        call. = FALSE
      )
    }
    return("sample")
  }

  if (scale_scope == "auto") "global" else scale_scope
}

#' @keywords internal
compute_scale_params_raster <- function(x, scale = c("none", "zscore", "minmax", "iqr", "mad")) {
  scale <- match.arg(scale)
  if (scale == "none") {
    return(list(method = "none", center = numeric(0), scale = numeric(0)))
  }

  if (scale %in% c("iqr", "mad")) {
    stop(
      "Out-of-core global raster scaling does not support '", scale,
      "'; compute scaling from the drawn sample with scale_scope = 'sample' (or 'auto').",
      call. = FALSE
    )
  }

  if (scale == "zscore") {
    stats_df <- terra::global(x, fun = c("mean", "sd"), na.rm = TRUE)
    center <- as.numeric(stats_df[["mean"]])
    sc <- as.numeric(stats_df[["sd"]])
    sc[is.na(sc) & is.finite(center)] <- 0.0
  } else {
    mm <- terra::minmax(x, compute = TRUE)
    center <- as.numeric(mm[1L, ])
    upper <- as.numeric(mm[2L, ])
    sc <- upper - center
  }

  bad_layers <- which(!is.finite(center) | !is.finite(sc))
  if (length(bad_layers) > 0L) {
    stop(
      "Non-finite global statistics encountered in raster layer(s): ",
      paste(bad_layers, collapse = ", "),
      ". Ensure no layer is entirely NA or contains Inf/-Inf values.",
      call. = FALSE
    )
  }

  zero_scale <- which(sc == 0)
  if (length(zero_scale) > 0L) {
    warning(
      "Zero-scale (constant or zero-variance) raster layer(s) detected at index: ",
      paste(zero_scale, collapse = ", "),
      ". Their scale factor has been set to 1.",
      call. = FALSE
    )
    sc[zero_scale] <- 1.0
  }

  list(
    method = scale,
    center = center,
    scale = sc
  )
}

#' @keywords internal
resolve_sample_size <- function(sample, ncell) {
  if (!is.numeric(sample) || length(sample) != 1L || !is.finite(sample) || sample <= 0) {
    stop("'sample' must be NULL, a fraction in (0, 1), or a positive integer cell count.", call. = FALSE)
  }

  ncell_num <- as.numeric(ncell)
  if (sample < 1) {
    n_target <- max(1, round(sample * ncell_num))
  } else {
    n_target <- floor(sample)
  }

  if (n_target > ncell_num) {
    warning(
      sprintf("Requested sample size (%g) exceeds raster ncell (%g); capping at %g.",
              n_target, ncell_num, ncell_num),
      call. = FALSE
    )
    n_target <- ncell_num
  }

  as.numeric(n_target)
}

#' @keywords internal
sample_raster_cells <- function(x, sample, method = c("regular", "random"), seed = NULL) {
  method <- match.arg(method)
  n_target <- resolve_sample_size(sample, terra::ncell(x))
  n_lyr <- terra::nlyr(x)

  samp <- with_local_seed(seed, {
    terra::spatSample(
      x,
      size = n_target,
      method = method,
      na.rm = TRUE,
      as.df = TRUE,
      values = TRUE,
      cells = TRUE,
      exhaustive = identical(method, "random"),
      warn = FALSE
    )
  })

  if (!is.data.frame(samp) || nrow(samp) == 0L) {
    stop(
      "Sampling returned 0 valid non-NA cells. Increase 'sample' or try sample_method = 'random'.",
      call. = FALSE
    )
  }

  if (ncol(samp) != (n_lyr + 1L)) {
    stop("Unexpected column structure returned by terra::spatSample().", call. = FALSE)
  }

  cell_indices <- as.numeric(samp[[1L]])
  mat <- coerce_feature_matrix(samp[, seq.int(2L, n_lyr + 1L), drop = FALSE])
  colnames(mat) <- names(x)

  list(mat = mat, cell_indices = cell_indices)
}

#' @keywords internal
extract_raster_spatial_meta <- function(x, cell_indices = NULL) {
  list(
    type = "SpatRaster",
    nrow = as.integer(terra::nrow(x)),
    ncol = as.integer(terra::ncol(x)),
    ncell = as.numeric(terra::ncell(x)),
    nlyr = as.integer(terra::nlyr(x)),
    extent = as.vector(terra::ext(x)),
    crs = as.character(terra::crs(x)),
    layer_names = names(x),
    cell_indices = cell_indices
  )
}

#' @keywords internal
extract_vector_spatial_meta <- function(x, vars) {
  coords <- tryCatch(
    {
      gtype <- terra::geomtype(x)
      xy <- if (identical(gtype, "points")) {
        terra::crds(x, df = FALSE)
      } else {
        terra::crds(terra::centroids(x, inside = FALSE), df = FALSE)
      }
      if (is.matrix(xy) && nrow(xy) == nrow(x) && ncol(xy) >= 2L) {
        xy[, 1:2, drop = FALSE]
      } else {
        NULL
      }
    },
    error = function(e) NULL
  )

  list(
    type = "SpatVector",
    geomtype = terra::geomtype(x),
    ngeom = as.integer(nrow(x)),
    crs = as.character(terra::crs(x)),
    vars = vars,
    coords = coords
  )
}

#' @keywords internal
template_from_spatial_meta <- function(meta) {
  if (is.null(meta) || !identical(meta$type, "SpatRaster")) {
    stop("Object does not contain SpatRaster spatial metadata.", call. = FALSE)
  }

  terra::rast(
    nrows = meta$nrow,
    ncols = meta$ncol,
    xmin = unname(meta$extent["xmin"]),
    xmax = unname(meta$extent["xmax"]),
    ymin = unname(meta$extent["ymin"]),
    ymax = unname(meta$extent["ymax"]),
    crs = meta$crs,
    nlyrs = 1L
  )
}

#' @keywords internal
resolve_raster_datatype <- function(present_vals) {
  if (length(present_vals) == 0L) {
    return("INT2S")
  }
  max_abs <- max(abs(present_vals))
  if (max_abs <= 32767L) "INT2S" else "INT4S"
}

#' @keywords internal
build_cluster_rat <- function(present_vals, noise_label, noise_as_na = FALSE, layer_name = "cluster") {
  if (length(present_vals) == 0L) {
    return(NULL)
  }
  present_vals <- sort(unique(as.integer(present_vals)))
  lbls <- ifelse(
    !isTRUE(noise_as_na) & present_vals == as.integer(noise_label),
    "Noise",
    paste("Cluster", present_vals)
  )
  rat <- data.frame(
    value = present_vals,
    label = lbls,
    stringsAsFactors = FALSE
  )
  names(rat)[2L] <- layer_name
  rat
}

#' @keywords internal
build_cluster_raster <- function(
    labels,
    template,
    noise_label = 0L,
    noise_as_na = FALSE,
    layer_name = "cluster",
    filename = "",
    overwrite = FALSE,
    wopt = list()) {
  if (length(labels) != terra::ncell(template)) {
    stop(
      sprintf(
        "Length of labels (%d) does not match template ncell (%d).",
        length(labels), as.integer(terra::ncell(template))
      ),
      call. = FALSE
    )
  }

  vals <- as.integer(labels)
  if (isTRUE(noise_as_na)) {
    vals[!is.na(vals) & vals == as.integer(noise_label)] <- NA_integer_
  }

  r <- terra::setValues(template, vals)
  present_vals <- sort(unique(vals[!is.na(vals)]))
  rat <- build_cluster_rat(
    present_vals = present_vals,
    noise_label = noise_label,
    noise_as_na = noise_as_na,
    layer_name = layer_name
  )

  if (!is.null(rat)) {
    levels(r) <- rat
  }
  names(r) <- layer_name

  if (nzchar(filename)) {
    if (is.null(wopt$datatype)) {
      wopt$datatype <- resolve_raster_datatype(present_vals)
    }
    r <- terra::writeRaster(
      r,
      filename = filename,
      overwrite = isTRUE(overwrite),
      wopt = wopt
    )
  }

  r
}

#' @keywords internal
predict_spatraster <- function(
    object,
    newdata,
    pred_xptr,
    max_dist_val = -1.0,
    return_distance = FALSE,
    threads_int = 1L,
    noise_as_na = FALSE,
    layer_name = "cluster",
    dist_layer_name = "voronoi_dist",
    filename = "",
    overwrite = FALSE,
    wopt = list(),
    chunk_rows = NULL) {
  if (!is.null(chunk_rows)) {
    if (!is.numeric(chunk_rows) || length(chunk_rows) != 1L ||
        !is.finite(chunk_rows) || chunk_rows < 1) {
      stop("'chunk_rows' must be NULL or a positive integer (>= 1).", call. = FALSE)
    }
    chunk_rows <- as.integer(chunk_rows)
  }

  # Align/subset bands by name when fitted feature names are all present
  if (!is.null(object$feature_names) && length(object$feature_names) == object$n_dim) {
    if (all(object$feature_names %in% names(newdata))) {
      if (!identical(names(newdata), object$feature_names)) {
        newdata <- newdata[[object$feature_names]]
      }
    }
  }

  if (terra::nlyr(newdata) != object$n_dim) {
    stop(
      sprintf(
        "newdata SpatRaster has %d layer(s), but fitted model expects %d feature(s).",
        terra::nlyr(newdata), object$n_dim
      ),
      call. = FALSE
    )
  }

  # Derive deterministic RAT categories from the model's Voronoi sphere labels
  possible_vals <- unique(as.integer(object$voronoi$labels))
  if (length(possible_vals) == 0L || max_dist_val >= 0.0) {
    possible_vals <- unique(c(possible_vals, as.integer(object$noise_label)))
  }
  if (isTRUE(noise_as_na)) {
    possible_vals <- setdiff(possible_vals, as.integer(object$noise_label))
  }
  possible_vals <- sort(possible_vals[!is.na(possible_vals)])

  rat <- build_cluster_rat(
    present_vals = possible_vals,
    noise_label = object$noise_label,
    noise_as_na = noise_as_na,
    layer_name = layer_name
  )

  n_out_lyrs <- if (isTRUE(return_distance)) 2L else 1L
  out <- terra::rast(newdata, nlyrs = n_out_lyrs)
  if (isTRUE(return_distance)) {
    names(out) <- c(layer_name, dist_layer_name)
    if (!is.null(rat)) {
      levels(out) <- list(rat, "")
    }
    if (nzchar(filename) && is.null(wopt$datatype)) {
      wopt$datatype <- "FLT4S"
    }
  } else {
    names(out) <- layer_name
    if (!is.null(rat)) {
      levels(out) <- rat
    }
    if (nzchar(filename) && is.null(wopt$datatype)) {
      wopt$datatype <- resolve_raster_datatype(possible_vals)
    }
  }

  reading_open <- FALSE
  writing_open <- FALSE
  on.exit(
    {
      if (reading_open) {
        try(terra::readStop(newdata), silent = TRUE)
      }
      if (writing_open) {
        try(terra::writeStop(out), silent = TRUE)
      }
    },
    add = TRUE
  )

  terra::readStart(newdata)
  reading_open <- TRUE

  b <- terra::writeStart(
    out,
    filename = as.character(filename)[1L],
    overwrite = isTRUE(overwrite),
    n = terra::nlyr(newdata) + n_out_lyrs,
    wopt = wopt
  )
  writing_open <- TRUE

  for (i in seq_len(b$n)) {
    block_start <- b$row[i]
    block_end <- block_start + b$nrows[i] - 1L
    step <- if (is.null(chunk_rows)) b$nrows[i] else chunk_rows
    r_cur <- block_start

    while (r_cur <= block_end) {
      r_len <- min(step, block_end - r_cur + 1L)
      mat <- terra::readValues(newdata, row = r_cur, nrows = r_len, mat = TRUE)
      if (storage.mode(mat) != "double") {
        storage.mode(mat) <- "double"
      }

      res <- voroclust_predict_matrix_cpp(
        predictor_xptr = pred_xptr,
        newdata = mat,
        center = object$scaling$center,
        scale = object$scaling$scale,
        max_dist = max_dist_val,
        return_distance = isTRUE(return_distance),
        num_threads = threads_int
      )

      vals <- as.integer(res$labels)
      if (isTRUE(noise_as_na)) {
        vals[!is.na(vals) & vals == as.integer(object$noise_label)] <- NA_integer_
      }

      if (isTRUE(return_distance)) {
        terra::writeValues(out, cbind(as.numeric(vals), res$distance), r_cur, r_len)
      } else {
        terra::writeValues(out, vals, r_cur, r_len)
      }

      r_cur <- r_cur + r_len
    }
  }

  out <- terra::writeStop(out)
  writing_open <- FALSE
  terra::readStop(newdata)
  reading_open <- FALSE

  out
}

#' Materialize a VoroClust Model as a Categorical SpatRaster
#'
#' Converts cluster assignments from a `voroclust_model` fitted on a full
#' `terra::SpatRaster` into a single-layer categorical `SpatRaster` with a
#' Raster Attribute Table (RAT), preserving CRS, extent, resolution, and input
#' `NA` masks.
#'
#' @param x A `voroclust_model` fitted on a `SpatRaster`.
#' @param noise_as_na Logical; if `TRUE`, converts noise pixels (`0L`, or `-1L` when `zero_based = TRUE`) to `NA_integer_`.
#' @param layer_name Character scalar naming the output raster layer and RAT category column (default `cluster`).
#' @param filename Optional output file path passed to [terra::writeRaster()].
#' @param overwrite Logical; overwrite existing `filename` if `TRUE`.
#' @param wopt Optional list of additional writing options passed to [terra::writeRaster()].
#' @param ... Additional arguments passed to methods.
#'
#' @return A single-layer categorical `terra::SpatRaster`.
#' @export
as_spatraster <- function(x, ...) {
  UseMethod("as_spatraster")
}

#' @rdname as_spatraster
#' @export
as_spatraster.voroclust_model <- function(
    x,
    noise_as_na = FALSE,
    layer_name = "cluster",
    filename = "",
    overwrite = FALSE,
    wopt = list(),
    ...) {
  meta <- x$spatial_meta
  if (is.null(meta) || !identical(meta$type, "SpatRaster")) {
    stop("as_spatraster() requires a 'voroclust_model' fitted on a SpatRaster.", call. = FALSE)
  }
  if (!is.null(meta$cell_indices)) {
    stop(
      "Model was fitted on a raster sample rather than all cells; use predict(model, raster) to materialize the full raster.",
      call. = FALSE
    )
  }

  tmpl <- template_from_spatial_meta(meta)
  build_cluster_raster(
    labels = x$labels,
    template = tmpl,
    noise_label = x$noise_label,
    noise_as_na = noise_as_na,
    layer_name = layer_name,
    filename = filename,
    overwrite = overwrite,
    wopt = wopt
  )
}

#' Extract VoroClust Sphere Centers as a Spatial Point SpatVector
#'
#' Converts the sphere cover centers from a spatially fitted `voroclust_model`
#' (`SpatRaster` or `SpatVector`) into a point `terra::SpatVector` with the
#' original CRS and sphere metadata attributes (`sphere_id`, `data_index`,
#' `count`, `enabled`, `active`, `cluster_id`, and `cell` for rasters).
#'
#' @param x A `voroclust_model` fitted on a `SpatRaster` or `SpatVector`.
#' @param only_enabled Logical; if `TRUE`, retains only non-border spheres
#'   (`enabled == TRUE`).
#' @param only_active Logical; if `TRUE`, retains only spheres belonging to
#'   active clusters (`active == TRUE`).
#' @param ... Additional arguments passed to methods.
#'
#' @return A point `terra::SpatVector`.
#' @export
as_spatvector <- function(x, ...) {
  UseMethod("as_spatvector")
}

#' @rdname as_spatvector
#' @export
as_spatvector.voroclust_model <- function(
    x,
    only_enabled = FALSE,
    only_active = FALSE,
    ...) {
  meta <- x$spatial_meta
  if (is.null(meta)) {
    stop("as_spatvector() requires a 'voroclust_model' fitted on a SpatRaster or SpatVector.", call. = FALSE)
  }

  sph <- x$spheres
  keep <- rep(TRUE, nrow(sph))
  if (isTRUE(only_enabled)) keep <- keep & isTRUE_vec(sph$enabled)
  if (isTRUE(only_active)) keep <- keep & isTRUE_vec(sph$active)
  sph <- sph[keep, , drop = FALSE]
  rownames(sph) <- NULL

  if (identical(meta$type, "SpatRaster")) {
    cells <- if (is.null(meta$cell_indices)) {
      sph$data_index
    } else {
      meta$cell_indices[sph$data_index]
    }
    tmpl <- template_from_spatial_meta(meta)
    xy <- if (nrow(sph) > 0L) {
      terra::xyFromCell(tmpl, cells)
    } else {
      matrix(numeric(0), nrow = 0L, ncol = 2L)
    }
    sph$cell <- as.numeric(cells)
    return(terra::vect(xy, atts = sph, crs = meta$crs))
  }

  if (identical(meta$type, "SpatVector")) {
    if (is.null(meta$coords)) {
      stop(
        "Spatial coordinates were not cached for this SpatVector (e.g., empty or unsupported geometries).",
        call. = FALSE
      )
    }
    xy <- if (nrow(sph) > 0L) {
      meta$coords[sph$data_index, , drop = FALSE]
    } else {
      matrix(numeric(0), nrow = 0L, ncol = 2L)
    }
    return(terra::vect(xy, atts = sph, crs = meta$crs))
  }

  stop("Unsupported spatial_meta type: ", meta$type, call. = FALSE)
}

#' @keywords internal
isTRUE_vec <- function(x) {
  !is.na(x) & as.logical(x)
}

#' @keywords internal
select_spatvector_vars <- function(x, vars = NULL) {
  df <- terra::as.data.frame(x, geom = NULL)
  if (ncol(df) == 0L) {
    stop("Input SpatVector contains no attribute columns.", call. = FALSE)
  }

  if (is.null(vars)) {
    is_num <- vapply(df, function(col) is.numeric(col) || is.integer(col), logical(1))
    vars <- names(df)[is_num]
    if (length(vars) == 0L) {
      stop("Input SpatVector contains no numeric or integer attribute columns.", call. = FALSE)
    }
  } else {
    if (!is.character(vars) || length(vars) == 0L) {
      stop("'vars' must be NULL or a non-empty character vector of column names.", call. = FALSE)
    }
    missing_vars <- setdiff(vars, names(df))
    if (length(missing_vars) > 0L) {
      stop("Column(s) not found in SpatVector: ", paste(missing_vars, collapse = ", "), call. = FALSE)
    }
  }

  list(
    mat = coerce_feature_matrix(df[, vars, drop = FALSE]),
    vars = vars
  )
}
