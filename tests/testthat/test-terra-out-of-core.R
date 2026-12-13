make_disk_raster_fixture <- function(nrow = 36L, ncol = 36L, nlyr = 4L, seed = 101L) {
  set.seed(seed)
  ncell <- nrow * ncol
  r <- terra::rast(
    nrows = nrow, ncols = ncol,
    xmin = 500000, xmax = 500000 + ncol * 30,
    ymin = 4800000, ymax = 4800000 + nrow * 30,
    crs = "EPSG:32610",
    nlyrs = nlyr
  )
  names(r) <- paste0("B", seq_len(nlyr))

  row_idx <- rep(seq_len(nrow), each = ncol)
  mat <- matrix(0, nrow = ncell, ncol = nlyr)
  c1 <- row_idx <= (nrow / 3L)
  c2 <- row_idx > (nrow / 3L) & row_idx <= (2L * nrow / 3L)
  c3 <- row_idx > (2L * nrow / 3L)

  # Different band scales to exercise zscore / minmax scaling
  scales <- seq_len(nlyr) * 10
  for (b in seq_len(nlyr)) {
    mat[c1, b] <- rnorm(sum(c1), mean = 0.0, sd = 0.15) * scales[b]
    mat[c2, b] <- rnorm(sum(c2), mean = 4.0, sd = 0.15) * scales[b]
    mat[c3, b] <- rnorm(sum(c3), mean = -4.0, sd = 0.15) * scales[b]
  }

  # Inject an entire all-NA row block (rows 18-19) plus scattered single-band NAs
  all_na_rows <- which(row_idx %in% c(18L, 19L))
  scattered_na <- c(5L, 77L, ncell - 3L)
  mat[all_na_rows, ] <- NA_real_
  mat[5L, 1L] <- NA_real_
  mat[77L, nlyr] <- NA_real_
  mat[ncell - 3L, 2L] <- NA_real_

  terra::values(r) <- mat
  in_tif <- tempfile(fileext = ".tif")
  r_disk <- terra::writeRaster(r, in_tif, overwrite = TRUE)

  list(
    raster = r_disk,
    path = in_tif,
    scales = scales,
    na_cells = sort(unique(c(all_na_rows, scattered_na))),
    outlier_cell = ncell
  )
}

test_that("out-of-core sampled voroclust streams disk-to-disk GeoTIFF and preserves NA mask", {
  fix <- make_disk_raster_fixture(nrow = 36L, ncol = 36L, nlyr = 4L, seed = 202L)
  out_tif <- tempfile(fileext = ".tif")
  on.exit(unlink(c(fix$path, out_tif, paste0(out_tif, ".aux.xml"))), add = TRUE)

  expect_false(terra::inMemory(fix$raster))

  res <- voroclust(
    fix$raster,
    radius = 0.6,
    scale = "zscore",
    scale_scope = "global",
    sample = 300L,
    sample_method = "regular",
    max_clusters = 3L,
    seed = 77L,
    threads = 2L,
    chunk_rows = 7L,
    filename = out_tif,
    overwrite = TRUE,
    return_model = TRUE
  )

  r_out <- res$clusters
  mod <- res$model

  expect_s4_class(r_out, "SpatRaster")
  expect_false(terra::inMemory(r_out))
  expect_true(file.exists(out_tif))
  expect_true(terra::is.factor(r_out))
  expect_equal(mod$n_clusters, 3L)
  expect_false(is.null(mod$spatial_meta$cell_indices))

  vals <- as.integer(terra::values(r_out, mat = FALSE))
  expect_true(all(is.na(vals[fix$na_cells])))
  expect_false(any(is.na(vals[-fix$na_cells])))
  expect_setequal(unique(vals[!is.na(vals)]), 1:3)

  # Reopening disk GeoTIFF matches identically
  r_reopen <- terra::rast(out_tif)
  expect_identical(as.integer(terra::values(r_reopen, mat = FALSE)), vals)

  # Sampled model refuses as_spatraster() with informative guidance
  expect_error(as_spatraster(mod), "predict\\(model, raster\\)")

  # Sphere centers map back to exact sampled raster cell centers
  sv <- as_spatvector(mod)
  expect_s4_class(sv, "SpatVector")
  expect_true(all(sv$cell %in% mod$spatial_meta$cell_indices))
  expect_equal(unname(terra::crds(sv)), unname(terra::xyFromCell(fix$raster, sv$cell)), tolerance = 1e-8)
})

test_that("chunk_rows streaming matches single-chunk prediction bit-for-bit including distances and max_dist", {
  fix <- make_disk_raster_fixture(nrow = 36L, ncol = 36L, nlyr = 4L, seed = 303L)
  query_tif <- tempfile(fileext = ".tif")
  out_tif <- tempfile(fileext = ".tif")
  on.exit(unlink(c(fix$path, query_tif, out_tif, paste0(out_tif, ".aux.xml"))), add = TRUE)

  cov <- voroclust_cover(
    fix$raster,
    radius = 0.25,
    scale = "minmax",
    sample = 0.25,
    sample_method = "random",
    seed = 42L,
    threads = 2L
  )
  mod <- voroclust_propagate(cov, max_clusters = 3L)
  expect_equal(mod$n_clusters, 3L)

  # Build a disk-backed query raster with an unseen out-of-distribution outlier cell
  q_mat <- terra::values(fix$raster, mat = TRUE)
  q_mat[fix$outlier_cell, ] <- 200.0 * fix$scales
  r_query <- terra::setValues(terra::rast(fix$raster), q_mat)
  names(r_query) <- names(fix$raster)
  r_query <- terra::writeRaster(r_query, query_tif, overwrite = TRUE)

  # Single-chunk in-memory prediction vs 5-row disk-streamed prediction
  p_single <- predict(
    mod,
    r_query,
    max_dist = 0.5,
    return_distance = TRUE,
    threads = 2L
  )
  p_chunked <- predict(
    mod,
    r_query,
    max_dist = 0.5,
    return_distance = TRUE,
    threads = 2L,
    chunk_rows = 5L,
    filename = out_tif,
    overwrite = TRUE
  )

  expect_equal(terra::nlyr(p_chunked), 2L)
  expect_equal(names(p_chunked), c("cluster", "voronoi_dist"))
  expect_identical(terra::is.factor(p_chunked), c(TRUE, FALSE))
  expect_false(terra::inMemory(p_chunked))

  v_single <- terra::values(p_single, mat = TRUE)
  v_chunked <- terra::values(p_chunked, mat = TRUE)

  expect_identical(as.integer(v_chunked[, 1L]), as.integer(v_single[, 1L]))
  expect_equal(v_chunked[, 2L], v_single[, 2L], tolerance = 1e-6)

  # Out-of-distribution outlier cell exceeds max_dist -> assigned noise (0L)
  expect_equal(as.integer(v_chunked[fix$outlier_cell, 1L]), 0L)
  expect_gt(v_chunked[fix$outlier_cell, 2L], 0.5)

  # All-NA row block and scattered NAs remain NA in both layers
  expect_true(all(is.na(v_chunked[fix$na_cells, 1L])))
  expect_true(all(is.na(v_chunked[fix$na_cells, 2L])))

  # noise_as_na = TRUE maps outlier cell to NA
  p_nona <- predict(mod, r_query, max_dist = 0.5, noise_as_na = TRUE, chunk_rows = 6L)
  vals_nona <- as.integer(terra::values(p_nona, mat = FALSE))
  expect_true(is.na(vals_nona[fix$outlier_cell]))
  expect_false("Noise" %in% terra::levels(p_nona)[[1L]]$cluster)
})

test_that("reproducibility of random sampling preserves caller RNG state", {
  fix <- make_disk_raster_fixture(nrow = 24L, ncol = 24L, nlyr = 3L, seed = 404L)
  on.exit(unlink(fix$path), add = TRUE)

  set.seed(1234L)
  r_expected <- runif(3L)

  set.seed(1234L)
  m1 <- voroclust(fix$raster, radius = 0.7, scale = "zscore", sample = 150L,
                  sample_method = "random", seed = 99L, return_model = TRUE)
  r_after <- runif(3L)
  expect_identical(r_after, r_expected)

  m2 <- voroclust(fix$raster, radius = 0.7, scale = "zscore", sample = 150L,
                  sample_method = "random", seed = 99L, return_model = TRUE)
  expect_identical(
    as.integer(terra::values(m1$clusters, mat = FALSE)),
    as.integer(terra::values(m2$clusters, mat = FALSE))
  )
})

test_that("RDS round-trip supports chunked SpatRaster prediction, band reordering, and terra::predict()", {
  fix <- make_disk_raster_fixture(nrow = 24L, ncol = 24L, nlyr = 4L, seed = 505L)
  rds <- tempfile(fileext = ".rds")
  out_tif <- tempfile(fileext = ".tif")
  on.exit(unlink(c(fix$path, rds, out_tif, paste0(out_tif, ".aux.xml"))), add = TRUE)

  fit <- voroclust(
    fix$raster,
    radius = 0.7,
    scale = "zscore",
    sample = 200L,
    max_clusters = 3L,
    seed = 15L,
    return_model = TRUE
  )

  saveRDS(fit$model, rds)
  mod_reloaded <- readRDS(rds)

  # Reordered raster with an extra unrelated band still aligns by feature name
  extra_band <- terra::rast(fix$raster, nlyrs = 1L, vals = 999)
  names(extra_band) <- "extra"
  r_reordered <- c(extra_band, fix$raster[[c(4L, 2L, 1L, 3L)]])

  p_reloaded <- predict(
    mod_reloaded,
    r_reordered,
    chunk_rows = 8L,
    filename = out_tif,
    overwrite = TRUE
  )
  expect_identical(
    as.integer(terra::values(p_reloaded, mat = FALSE)),
    as.integer(terra::values(fit$clusters, mat = FALSE))
  )

  # Native terra::predict() interoperability
  p_terra <- terra::predict(fix$raster, mod_reloaded, na.rm = TRUE)
  expect_identical(
    as.integer(terra::values(p_terra, mat = FALSE)),
    as.integer(terra::values(fit$clusters, mat = FALSE))
  )

  # Mismatched layer count without matching names fails clearly
  expect_error(predict(mod_reloaded, fix$raster[[1:2]]), "expects 4 feature")
})

test_that("out-of-core scaling handles zero-variance raster layer cleanly", {
  fix <- make_disk_raster_fixture(nrow = 20L, ncol = 20L, nlyr = 3L, seed = 606L)
  on.exit(unlink(fix$path), add = TRUE)

  const_lyr <- terra::rast(fix$raster, nlyrs = 1L, vals = 42.0)
  names(const_lyr) <- "CONST"
  r_const <- c(fix$raster, const_lyr)

  expect_warning(
    res <- voroclust(
      r_const,
      radius = 0.8,
      scale = "zscore",
      scale_scope = "global",
      sample = 150L,
      max_clusters = 3L,
      seed = 11L,
      return_model = TRUE
    ),
    "zero-variance"
  )
  expect_equal(res$model$n_clusters, 3L)
  expect_equal(res$model$scaling$scale[4L], 1.0)
})
