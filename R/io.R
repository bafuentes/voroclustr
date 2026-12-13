#' Save a VoroClust Sphere Cover (and Optional k-d Tree) to Binary Files
#'
#' Persists the precomputed VoroClust sphere cover (and optionally the data
#' k-d tree) using VoroClust's native `.bin` format alongside a lightweight
#' `_meta.rds` sidecar storing scaling parameters, feature names, and spatial
#' metadata. Reloading with [load_voroclust_bin()] skips the expensive sphere
#' cover generation stage so `detail_ceiling`, `descent_limit`, `max_clusters`,
#' and `noise_threshold` can be tuned across R sessions.
#'
#' @param object A live `voroclust_cover` or `voroclust_model` object.
#' @param prefix File path prefix (without extension). Creates
#'   `<prefix>_spheres.bin`, `<prefix>_meta.rds`, and optionally
#'   `<prefix>_tree.bin`.
#' @param save_tree Logical; if `TRUE` (default) and the cover was constructed
#'   with an active data k-d tree, also writes `<prefix>_tree.bin`.
#' @param overwrite Logical; if `FALSE` (default), errors if any target output
#'   file already exists.
#'
#' @return Invisibly returns a named list with paths `spheres`, `tree` (or
#'   `NULL`), and `meta`.
#' @export
save_voroclust_bin <- function(object, prefix, save_tree = TRUE, overwrite = FALSE) {
  if (!is.character(prefix) || length(prefix) != 1L || !nzchar(prefix)) {
    stop("'prefix' must be a non-empty character scalar.", call. = FALSE)
  }

  if (inherits(object, "voroclust_cover")) {
    xptr <- object$xptr
  } else if (inherits(object, "voroclust_model")) {
    xptr <- object$cover_xptr
  } else {
    stop("'object' must be a 'voroclust_cover' or 'voroclust_model' object.", call. = FALSE)
  }

  if (voroclust_xptr_is_null_cpp(xptr)) {
    stop("Underlying VoroClust C++ cover pointer is null; cannot export binary files.", call. = FALSE)
  }

  spheres_path <- paste0(prefix, "_spheres.bin")
  tree_path <- paste0(prefix, "_tree.bin")
  meta_path <- paste0(prefix, "_meta.rds")

  tree_mode <- resolve_tree_mode(object$params$use_data_tree)
  has_tree <- isTRUE(save_tree) &&
    ((tree_mode == -1L && object$n_dim <= 100L) || tree_mode == 1L)

  targets <- c(spheres_path, meta_path, if (has_tree) tree_path)
  if (!isTRUE(overwrite)) {
    existing <- targets[file.exists(targets)]
    if (length(existing) > 0L) {
      stop(
        "Target file(s) already exist (set overwrite = TRUE to replace): ",
        paste(existing, collapse = ", "),
        call. = FALSE
      )
    }
  }

  parent_dir <- dirname(prefix)
  if (!dir.exists(parent_dir)) {
    dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
  }

  voroclust_write_spheres_bin_cpp(xptr, spheres_path)

  written_tree <- NULL
  if (has_tree) {
    voroclust_write_tree_bin_cpp(xptr, tree_path)
    written_tree <- tree_path
  }

  meta <- list(
    n_obs = object$n_obs,
    n_valid = object$n_valid,
    n_dim = object$n_dim,
    n_spheres = object$n_spheres,
    feature_names = object$feature_names,
    scaling = object$scaling,
    spatial_meta = object$spatial_meta,
    params = object$params,
    has_tree = has_tree
  )
  saveRDS(meta, meta_path)

  invisible(list(
    spheres = spheres_path,
    tree = written_tree,
    meta = meta_path
  ))
}

#' Reload a Saved VoroClust Binary Sphere Cover
#'
#' Reconstructs a live `voroclust_cover` object from binary files previously
#' written by [save_voroclust_bin()], paired with the original input data `x`.
#' Sphere selection and interior point counting are skipped completely; only
#' the sphere connectivity graph is rebuilt so [voroclust_propagate()] can run
#' immediately.
#'
#' @param x The original input data (`matrix`, `data.frame`,
#'   `terra::SpatRaster`, or `terra::SpatVector`) used when saving the cover.
#' @param prefix File path prefix passed to [save_voroclust_bin()].
#' @param threads Optional integer thread count (defaults to the saved cover's
#'   `threads`).
#' @param load_tree Logical; if `TRUE` and `<prefix>_tree.bin` exists, loads
#'   the saved binary k-d tree. Default `FALSE` skips k-d tree loading since
#'   preloaded spheres do not require the data tree for propagation.
#' @param verbose Logical; print C++ stage timings.
#'
#' @return A live `voroclust_cover` S3 object ready for [voroclust_propagate()].
#' @export
load_voroclust_bin <- function(
    x,
    prefix,
    threads = NULL,
    load_tree = FALSE,
    verbose = FALSE) {
  if (!is.character(prefix) || length(prefix) != 1L || !nzchar(prefix)) {
    stop("'prefix' must be a non-empty character scalar.", call. = FALSE)
  }

  spheres_path <- paste0(prefix, "_spheres.bin")
  tree_path <- paste0(prefix, "_tree.bin")
  meta_path <- paste0(prefix, "_meta.rds")

  if (!file.exists(meta_path)) {
    stop("Metadata file not found: ", meta_path, call. = FALSE)
  }
  if (!file.exists(spheres_path)) {
    stop("Sphere binary file not found: ", spheres_path, call. = FALSE)
  }

  meta <- readRDS(meta_path)

  if (inherits(x, "SpatRaster")) {
    if (!is.null(meta$feature_names) && all(meta$feature_names %in% names(x))) {
      if (!identical(names(x), meta$feature_names)) {
        x <- x[[meta$feature_names]]
      }
    }

    if (!is.null(meta$spatial_meta$cell_indices)) {
      ext_vals <- terra::extract(x, meta$spatial_meta$cell_indices)
      if (is.data.frame(ext_vals) && "ID" %in% names(ext_vals) &&
          ncol(ext_vals) == (terra::nlyr(x) + 1L)) {
        ext_vals <- ext_vals[, -1L, drop = FALSE]
      }
      mat <- coerce_feature_matrix(ext_vals, expected_names = meta$feature_names)
    } else {
      mat <- terra::values(x, mat = TRUE)
      if (storage.mode(mat) != "double") {
        storage.mode(mat) <- "double"
      }
    }
  } else if (inherits(x, "SpatVector")) {
    mat <- select_spatvector_vars(x, vars = meta$feature_names)$mat
  } else {
    mat <- coerce_feature_matrix(x, expected_names = meta$feature_names)
  }

  if (nrow(mat) != meta$n_obs || ncol(mat) != meta$n_dim) {
    stop(
      sprintf(
        "Input dimensions (%d x %d) do not match saved cover (%d x %d).",
        nrow(mat), ncol(mat), meta$n_obs, meta$n_dim
      ),
      call. = FALSE
    )
  }

  n_valid_now <- sum(rowSums(!is.finite(mat)) == 0L)
  if (n_valid_now != meta$n_valid) {
    stop(
      sprintf(
        "Input has %d valid finite observations, but saved cover expects %d.",
        n_valid_now, meta$n_valid
      ),
      call. = FALSE
    )
  }

  use_tree_file <- ""
  tree_opt <- "no"
  if (isTRUE(load_tree) && isTRUE(meta$has_tree) && file.exists(tree_path)) {
    use_tree_file <- tree_path
    tree_opt <- "yes"
  }

  threads_int <- if (is.null(threads)) meta$params$threads else validate_threads(threads)

  cov <- build_cover_from_matrix(
    mat = mat,
    radius = meta$params$radius,
    scale = meta$scaling$method,
    seed = meta$params$seed,
    threads = threads_int,
    use_data_tree = tree_opt,
    tree_file = use_tree_file,
    spheres_file = spheres_path,
    verbose = verbose,
    scaling = meta$scaling,
    spatial_meta = meta$spatial_meta
  )

  # Preserve original extra params (sample metadata, etc.)
  extra_names <- setdiff(names(meta$params), names(cov$params))
  if (length(extra_names) > 0L) {
    cov$params <- c(cov$params, meta$params[extra_names])
  }
  cov
}
