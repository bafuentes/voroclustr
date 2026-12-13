test_that("iqr and mad scaling parameters match stats::median, stats::IQR, and stats::mad", {
  set.seed(101L)
  x <- cbind(
    b1 = c(rnorm(100L, 10, 2), NA_real_, Inf),
    b2 = c(rexp(100L, rate = 0.5), 5.0, 1.0)
  )
  valid <- rowSums(!is.finite(x)) == 0L
  xf <- x[valid, , drop = FALSE]

  fit_iqr <- voroclust(x, radius = 0.8, scale = "iqr", seed = 11L)
  expect_equal(fit_iqr$scaling$method, "iqr")
  expect_equal(fit_iqr$scaling$center, unname(apply(xf, 2L, stats::median)), tolerance = 1e-12)
  expect_equal(fit_iqr$scaling$scale, unname(apply(xf, 2L, stats::IQR)), tolerance = 1e-12)

  fit_mad <- voroclust(x, radius = 0.8, scale = "mad", seed = 11L)
  expect_equal(fit_mad$scaling$method, "mad")
  expect_equal(fit_mad$scaling$center, unname(apply(xf, 2L, stats::median)), tolerance = 1e-12)
  expect_equal(fit_mad$scaling$scale, unname(apply(xf, 2L, stats::mad)), tolerance = 1e-12)

  # Single-column matrix edge case
  x1 <- x[, 1L, drop = FALSE]
  f1_iqr <- voroclust(x1, radius = 0.5, scale = "iqr", seed = 11L)
  f1_mad <- voroclust(x1, radius = 0.5, scale = "mad", seed = 11L)
  expect_equal(f1_iqr$scaling$scale, stats::IQR(xf[, 1L]), tolerance = 1e-12)
  expect_equal(f1_mad$scaling$scale, stats::mad(xf[, 1L]), tolerance = 1e-12)
})

test_that("Policy A enforces sample-only scope for iqr/mad on out-of-core SpatRaster and resists hot pixels", {
  set.seed(202L)
  nrow <- 30L
  ncol <- 30L
  nlyr <- 3L
  ncell <- nrow * ncol

  r <- terra::rast(nrows = nrow, ncols = ncol, nlyrs = nlyr, crs = "EPSG:32610")
  names(r) <- paste0("B", seq_len(nlyr))

  row_idx <- rep(seq_len(nrow), each = ncol)
  mat <- matrix(0, nrow = ncell, ncol = nlyr)
  scales <- c(10, 50, 200)
  for (b in seq_len(nlyr)) {
    mat[row_idx <= 10L, b] <- rnorm(300L, 0.0, 0.15) * scales[b]
    mat[row_idx > 10L & row_idx <= 20L, b] <- rnorm(300L, 4.0, 0.15) * scales[b]
    mat[row_idx > 20L, b] <- rnorm(300L, -4.0, 0.15) * scales[b]
  }

  # Inject extreme hot-pixel artifacts into the training scene + NAs
  mat[c(1L, 2L, 3L), ] <- 500.0 * rep(scales, each = 3L)
  mat[c(15L, 450L), 1L] <- NA_real_
  terra::values(r) <- mat

  tif <- tempfile(fileext = ".tif")
  on.exit(unlink(tif), add = TRUE)
  r_disk <- terra::writeRaster(r, tif, overwrite = TRUE)

  # scale_scope = "auto" resolves to "global" for zscore/minmax
  cov_z <- voroclust_cover(r_disk, radius = 0.8, scale = "zscore", sample = 200L, seed = 42L)
  expect_equal(cov_z$params$scale_scope, "global")

  for (sc in c("iqr", "mad")) {
    # Explicit global scope is rejected under Policy A
    expect_error(
      voroclust_cover(r_disk, radius = 0.25, scale = sc, sample = 300L, scale_scope = "global"),
      "scale_scope = 'global' is only supported"
    )
    expect_error(
      voroclust(r_disk, radius = 0.25, scale = sc, sample = 300L, scale_scope = "global"),
      "scale_scope = 'global' is only supported"
    )
    expect_error(
      estimate_radius(r_disk, k = 8L, sample_size = 200L, scale = sc, scale_scope = "global"),
      "scale_scope = 'global' is only supported"
    )

    # Default scale_scope = "auto" resolves to "sample" and resists hot pixels
    # radius = 0.25 keeps 2*r = 0.50 well below both IQR (~0.89) and MAD (~1.20) inter-cluster gaps
    res_ooc <- voroclust(
      r_disk,
      radius = 0.25,
      scale = sc,
      sample = 300L,
      noise_threshold = 0.03,
      seed = 42L,
      threads = 2L,
      return_model = TRUE
    )
    expect_equal(res_ooc$model$n_clusters, 3L)
    expect_equal(res_ooc$model$scaling$method, sc)
    expect_equal(res_ooc$model$params$scale_scope, "sample")

    vals <- as.integer(terra::values(res_ooc$clusters, mat = FALSE))
    expect_true(all(is.na(vals[c(15L, 450L)])))

    # Full in-memory SpatRaster (sample = NULL) still computes exact complete-case iqr/mad
    res_mem <- voroclust(
      r_disk,
      radius = 0.25,
      scale = sc,
      noise_threshold = 0.03,
      seed = 42L,
      threads = 2L,
      return_model = TRUE
    )
    expect_equal(res_mem$model$n_clusters, 3L)
    expect_equal(res_mem$model$scaling$method, sc)
  }
})

test_that("degenerate zero-IQR and zero-MAD columns warn and fall back to scale = 1", {
  set.seed(303L)
  x <- cbind(
    normal = c(rnorm(50L, 0, 0.2), rnorm(50L, 5, 0.2)),
    sparse_mad = c(rep(0, 60L), rnorm(40L, 2, 0.1)), # >50% identical -> MAD = 0, IQR > 0
    sparse_iqr = c(rep(0, 80L), rnorm(20L, 2, 0.1))  # >75% identical -> IQR = 0, MAD = 0
  )

  expect_warning(
    f_mad <- voroclust(x, radius = 0.6, scale = "mad", seed = 5L),
    "Zero-scale"
  )
  expect_equal(f_mad$scaling$scale[2L], 1.0)
  expect_equal(f_mad$scaling$scale[3L], 1.0)
  expect_false(any(is.na(f_mad$labels)))

  expect_warning(
    f_iqr <- voroclust(x, radius = 0.6, scale = "iqr", seed = 5L),
    "Zero-scale"
  )
  expect_gt(f_iqr$scaling$scale[2L], 0)
  expect_equal(f_iqr$scaling$scale[3L], 1.0)

  # Same degenerate raster layer check on sampled SpatRaster path (auto -> sample)
  r <- terra::rast(nrows = 10L, ncols = 10L, nlyrs = 3L, crs = "EPSG:32610")
  names(r) <- colnames(x)
  terra::values(r) <- x

  expect_warning(
    res_r <- voroclust(r, radius = 0.6, scale = "mad", sample = 80L,
                       seed = 5L, return_model = TRUE),
    "Zero-scale"
  )
  expect_equal(res_r$model$params$scale_scope, "sample")
  expect_equal(res_r$model$scaling$scale[2L], 1.0)
  expect_equal(res_r$model$scaling$scale[3L], 1.0)
})

test_that("estimate_radius, SpatVector, RDS, and binary I/O support iqr and mad", {
  set.seed(404L)
  x <- rbind(
    matrix(rnorm(80L * 3L, 0, 0.2), ncol = 3L),
    matrix(rnorm(80L * 3L, 5, 0.2), ncol = 3L)
  )
  colnames(x) <- c("b1", "b2", "b3")

  r <- terra::rast(nrows = 16L, ncols = 10L, nlyrs = 3L, crs = "EPSG:32610")
  names(r) <- colnames(x)
  terra::values(r) <- x

  v <- terra::vect(cbind(seq_len(nrow(x)), seq_len(nrow(x))),
                   atts = as.data.frame(x), crs = "EPSG:32610")

  for (sc in c("iqr", "mad")) {
    est_m <- estimate_radius(x, k = 8L, sample_size = 120L, scale = sc, seed = 7L)
    est_r <- estimate_radius(r, k = 8L, sample_size = 120L, scale = sc, seed = 7L)
    est_v <- estimate_radius(v, k = 8L, sample_size = 120L, scale = sc, seed = 7L)
    expect_equal(est_m$scale, sc)
    expect_equal(est_r$scale, sc)
    expect_equal(est_v$scale, sc)
    expect_true(all(est_m$candidates > 0))
    expect_true(all(est_r$candidates > 0))
    expect_true(all(est_v$candidates > 0))

    # SpatVector clustering
    v_res <- voroclust(v, radius = est_v$candidates["moderate"], scale = sc, seed = 9L, return_model = TRUE)
    expect_equal(v_res$model$n_clusters, 2L)
    expect_equal(v_res$model$scaling$method, sc)

    # Binary save/load preserves iqr/mad scaling identically
    pref <- file.path(tempdir(), paste0("vc_rob_", sc))
    on.exit(unlink(paste0(pref, c("_spheres.bin", "_tree.bin", "_meta.rds"))), add = TRUE)
    cov <- voroclust_cover(x, radius = est_m$candidates["moderate"], scale = sc, seed = 9L)
    m_orig <- voroclust_propagate(cov)
    save_voroclust_bin(cov, prefix = pref, save_tree = FALSE, overwrite = TRUE)
    cov_reload <- load_voroclust_bin(x, prefix = pref)
    m_reload <- voroclust_propagate(cov_reload)
    expect_identical(m_reload$labels, m_orig$labels)
    expect_equal(m_reload$scaling, m_orig$scaling)
  }
})
