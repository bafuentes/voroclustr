#' @keywords internal
coerce_feature_matrix <- function(x, expected_names = NULL) {
  if (is.data.frame(x)) {
    non_num <- !vapply(x, function(col) is.numeric(col) || is.integer(col), logical(1))
    if (any(non_num)) {
      bad <- paste(names(x)[non_num], collapse = ", ")
      stop("All columns must be numeric or integer; non-numeric columns: ", bad, call. = FALSE)
    }
    mat <- as.matrix(x)
    storage.mode(mat) <- "double"
  } else if (is.matrix(x)) {
    if (!is.numeric(x) && !is.integer(x)) {
      stop("Input matrix must be numeric or integer.", call. = FALSE)
    }
    mat <- x
    if (storage.mode(mat) != "double") {
      storage.mode(mat) <- "double"
    }
  } else {
    stop("Expected a numeric matrix or data.frame.", call. = FALSE)
  }

  if (!is.null(expected_names) && !is.null(colnames(mat))) {
    if (all(expected_names %in% colnames(mat))) {
      mat <- mat[, expected_names, drop = FALSE]
    }
  }

  mat
}

#' @keywords internal
compute_scale_params_matrix <- function(x, scale = c("none", "zscore", "minmax", "iqr", "mad")) {
  scale <- match.arg(scale)
  if (scale == "none") {
    return(list(method = "none", center = numeric(0), scale = numeric(0)))
  }

  finite_rows <- rowSums(!is.finite(x)) == 0L
  if (!any(finite_rows)) {
    stop("Input contains no complete finite observations.", call. = FALSE)
  }

  xf <- x[finite_rows, , drop = FALSE]

  if (scale == "zscore") {
    center <- colMeans(xf)
    sc <- apply(xf, 2L, stats::sd)
  } else if (scale == "minmax") {
    center <- apply(xf, 2L, min)
    upper <- apply(xf, 2L, max)
    sc <- upper - center
  } else if (scale == "iqr") {
    qs <- apply(xf, 2L, stats::quantile, probs = c(0.25, 0.50, 0.75), names = FALSE)
    center <- as.numeric(qs[2L, ])
    sc <- as.numeric(qs[3L, ] - qs[1L, ])
  } else {
    center <- as.numeric(apply(xf, 2L, stats::median))
    sc <- vapply(
      seq_len(ncol(xf)),
      function(j) stats::mad(xf[, j], center = center[j], constant = 1.4826),
      numeric(1)
    )
  }

  sc[!is.finite(sc)] <- 0.0

  zero_scale <- which(sc == 0)
  if (length(zero_scale) > 0L) {
    warning(
      "Zero-scale (constant, zero-variance, or degenerate ", scale,
      ") feature(s) detected at column(s): ",
      paste(zero_scale, collapse = ", "),
      ". Their scale factor has been set to 1.",
      call. = FALSE
    )
    sc[zero_scale] <- 1.0
  }

  list(
    method = scale,
    center = as.numeric(center),
    scale = as.numeric(sc)
  )
}

#' @keywords internal
resolve_seed <- function(seed) {
  if (is.null(seed)) {
    return(sample.int(.Machine$integer.max, 1L))
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 1) {
    stop("'seed' must be NULL or a single positive integer (>= 1).", call. = FALSE)
  }
  as.integer(seed)
}

#' @keywords internal
resolve_tree_mode <- function(use_data_tree) {
  if (is.logical(use_data_tree) && length(use_data_tree) == 1L && !is.na(use_data_tree)) {
    return(if (use_data_tree) 1L else 0L)
  }
  use_data_tree <- match.arg(as.character(use_data_tree), c("auto", "yes", "no"))
  switch(use_data_tree, auto = -1L, yes = 1L, no = 0L)
}

#' @keywords internal
validate_radius <- function(radius) {
  if (!is.numeric(radius) || length(radius) != 1L || !is.finite(radius) || radius <= 0) {
    stop("'radius' must be a single strictly positive finite number.", call. = FALSE)
  }
  as.numeric(radius)
}

#' @keywords internal
validate_propagation_params <- function(detail_ceiling, descent_limit, max_clusters, noise_threshold) {
  if (!is.numeric(detail_ceiling) || length(detail_ceiling) != 1L ||
      !is.finite(detail_ceiling) || detail_ceiling < 0 || detail_ceiling > 1) {
    stop("'detail_ceiling' must be a finite number in [0, 1].", call. = FALSE)
  }
  if (!is.numeric(descent_limit) || length(descent_limit) != 1L ||
      !is.finite(descent_limit) || descent_limit < 0 || descent_limit > 1) {
    stop("'descent_limit' must be a finite number in [0, 1].", call. = FALSE)
  }
  if (detail_ceiling <= descent_limit) {
    warning("'detail_ceiling' should generally be strictly greater than 'descent_limit'.", call. = FALSE)
  }

  if (!is.null(max_clusters) && !is.null(noise_threshold)) {
    stop("'max_clusters' and 'noise_threshold' are mutually exclusive; specify at most one.", call. = FALSE)
  }

  post_mode <- 0L
  mc <- 0L
  nt <- 0.0

  if (!is.null(max_clusters)) {
    if (!is.numeric(max_clusters) || length(max_clusters) != 1L ||
        !is.finite(max_clusters) || max_clusters < 1) {
      stop("'max_clusters' must be NULL or a positive integer (>= 1).", call. = FALSE)
    }
    post_mode <- 1L
    mc <- as.integer(max_clusters)
  } else if (!is.null(noise_threshold)) {
    if (!is.numeric(noise_threshold) || length(noise_threshold) != 1L ||
        !is.finite(noise_threshold) || noise_threshold < 0 || noise_threshold > 1) {
      stop("'noise_threshold' must be NULL or a finite number in [0, 1].", call. = FALSE)
    }
    post_mode <- 2L
    nt <- as.numeric(noise_threshold)
  }

  list(
    detail_ceiling = as.numeric(detail_ceiling),
    descent_limit = as.numeric(descent_limit),
    post_mode = post_mode,
    max_clusters = mc,
    noise_threshold = nt
  )
}

#' @keywords internal
validate_threads <- function(threads) {
  if (!is.numeric(threads) || length(threads) != 1L || !is.finite(threads)) {
    stop("'threads' must be a single finite integer (use 0 or -1 for all available cores).", call. = FALSE)
  }
  as.integer(threads)
}
