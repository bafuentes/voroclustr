make_synthetic_raster <- function(nrow = 24L, ncol = 24L, nlyr = 4L, seed = 42L) {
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

  # Three spatially coherent spectral classes across rows
  row_idx <- rep(seq_len(nrow), each = ncol)
  mat <- matrix(0, nrow = ncell, ncol = nlyr)
  c1 <- row_idx <= 8L
  c2 <- row_idx > 8L & row_idx <= 16L
  c3 <- row_idx > 16L

  mat[c1, ] <- rnorm(sum(c1) * nlyr, mean = 0.0, sd = 0.15)
  mat[c2, ] <- rnorm(sum(c2) * nlyr, mean = 4.0, sd = 0.15)
  mat[c3, ] <- rnorm(sum(c3) * nlyr, mean = -4.0, sd = 0.15)

  # Tiny 4-pixel anomaly in top-left corner for noise_threshold testing
  outlier_cells <- c(1L, 2L, ncol + 1L, ncol + 2L)
  mat[outlier_cells, ] <- rnorm(length(outlier_cells) * nlyr, mean = 15.0, sd = 0.05)

  # Inject NA mask across single-band and multi-band pixels
  na_cells <- c(10L, 50L, 120L, ncell)
  mat[10L, 1L] <- NA_real_
  mat[50L, ] <- NA_real_
  mat[120L, nlyr] <- NA_real_
  mat[ncell, 2L] <- NA_real_

  terra::values(r) <- mat
  list(raster = r, na_cells = na_cells, outlier_cells = outlier_cells)
}

test_that("voroclust.SpatRaster preserves CRS, extent, NA mask, and builds categorical RAT", {
  fix <- make_synthetic_raster(nrow = 24L, ncol = 24L, nlyr = 4L, seed = 101L)
  res <- voroclust(
    fix$raster,
    radius = 0.7,
    noise_threshold = 0.02,
    seed = 55L,
    threads = 2L,
    return_model = TRUE
  )

  r_cl <- res$clusters
  mod <- res$model

  expect_s4_class(r_cl, "SpatRaster")
  expect_s3_class(mod, "voroclust_model")
  expect_equal(terra::nlyr(r_cl), 1L)
  expect_equal(terra::nrow(r_cl), terra::nrow(fix$raster))
  expect_equal(terra::ncol(r_cl), terra::ncol(fix$raster))
  expect_equal(as.vector(terra::ext(r_cl)), as.vector(terra::ext(fix$raster)))
  expect_true(terra::same.crs(r_cl, fix$raster))

  # Categorical RAT check
  expect_true(terra::is.factor(r_cl))
  rat <- terra::levels(r_cl)[[1L]]
  expect_equal(names(rat)[2L], "cluster")
  expect_true("Noise" %in% rat$cluster)
  expect_equal(mod$n_clusters, 3L)

  # Exact NA inheritance and 0L noise assignment
  vals <- as.integer(terra::values(r_cl, mat = FALSE))
  expect_true(all(is.na(vals[fix$na_cells])))
  expect_false(any(is.na(vals[-fix$na_cells])))
  expect_true(all(vals[fix$outlier_cells] == 0L))
  expect_setequal(unique(vals[!is.na(vals)]), 0:3)

  # noise_as_na = TRUE converts noise pixels to NA while preserving 1..K
  r_nona <- as_spatraster(mod, noise_as_na = TRUE, layer_name = "pyrome")
  vals_nona <- as.integer(terra::values(r_nona, mat = FALSE))
  expect_true(all(is.na(vals_nona[c(fix$na_cells, fix$outlier_cells)])))
  expect_setequal(unique(vals_nona[!is.na(vals_nona)]), 1:3)
  expect_equal(names(r_nona), "pyrome")
  expect_false("Noise" %in% terra::levels(r_nona)[[1L]]$pyrome)
})

test_that("voroclust.SpatRaster writes disk-backed GeoTIFF preserving RAT and values", {
  fix <- make_synthetic_raster(nrow = 18L, ncol = 18L, nlyr = 3L, seed = 7L)
  tif <- tempfile(fileext = ".tif")
  on.exit(unlink(c(tif, paste0(tif, ".aux.xml"))), add = TRUE)

  r_disk <- voroclust(
    fix$raster,
    radius = 0.7,
    noise_threshold = 0.03,
    seed = 19L,
    filename = tif,
    overwrite = TRUE
  )

  expect_true(file.exists(tif))
  expect_false(terra::inMemory(r_disk))

  r_reopen <- terra::rast(tif)
  expect_identical(
    as.integer(terra::values(r_reopen, mat = FALSE)),
    as.integer(terra::values(r_disk, mat = FALSE))
  )
  expect_true(all(is.na(terra::values(r_reopen, mat = FALSE)[fix$na_cells])))
})

test_that("simulated hyperspectral SpatRaster (D > 100) clusters cleanly via brute-force path", {
  fix <- make_synthetic_raster(nrow = 15L, ncol = 15L, nlyr = 105L, seed = 31L)
  res <- voroclust(
    fix$raster,
    radius = 3.5,
    max_clusters = 3L,
    seed = 88L,
    threads = 2L,
    return_model = TRUE
  )

  expect_equal(res$model$n_dim, 105L)
  expect_equal(res$model$n_clusters, 3L)
  vals <- as.integer(terra::values(res$clusters, mat = FALSE))
  expect_true(all(is.na(vals[fix$na_cells])))
  expect_setequal(unique(vals[!is.na(vals)]), 1:3)
})

test_that("modular SpatRaster cover -> propagate -> as_spatraster & as_spatvector + RDS round-trip", {
  fix <- make_synthetic_raster(nrow = 18L, ncol = 18L, nlyr = 3L, seed = 44L)
  cov <- voroclust_cover(fix$raster, radius = 0.7, scale = "zscore", seed = 12L)
  expect_s3_class(cov, "voroclust_cover")

  m1 <- voroclust_propagate(cov, max_clusters = 3L)
  m2 <- voroclust_propagate(cov, max_clusters = 2L)

  r1 <- as_spatraster(m1)
  r2 <- as_spatraster(m2)
  expect_setequal(unique(stats::na.omit(as.integer(terra::values(r1, mat = FALSE)))), 1:3)
  expect_setequal(unique(stats::na.omit(as.integer(terra::values(r2, mat = FALSE)))), 1:2)

  # Extract sphere centers as point SpatVector
  sv_all <- as_spatvector(m1)
  sv_en <- as_spatvector(m1, only_enabled = TRUE, only_active = TRUE)
  expect_s4_class(sv_all, "SpatVector")
  expect_true(terra::same.crs(sv_all, fix$raster))
  expect_equal(nrow(sv_all), m1$n_spheres)
  expect_lte(nrow(sv_en), nrow(sv_all))
  expect_true(all(!(sv_all$cell %in% fix$na_cells)))

  # Verify sphere center coordinates match raster cell centers
  expected_xy <- terra::xyFromCell(fix$raster, sv_all$cell)
  expect_equal(unname(terra::crds(sv_all)), unname(expected_xy), tolerance = 1e-8)

  # RDS round-trip keeps as_spatraster() and as_spatvector() functional
  rds <- tempfile(fileext = ".rds")
  on.exit(unlink(rds), add = TRUE)
  saveRDS(m1, rds)
  m1_reloaded <- readRDS(rds)

  r1_reloaded <- as_spatraster(m1_reloaded)
  sv_reloaded <- as_spatvector(m1_reloaded)
  expect_identical(
    as.integer(terra::values(r1_reloaded, mat = FALSE)),
    as.integer(terra::values(r1, mat = FALSE))
  )
  expect_equal(unname(terra::crds(sv_reloaded)), unname(terra::crds(sv_all)))
})

test_that("voroclust.SpatVector and predict() work on points and polygons without mutating input", {
  set.seed(202L)
  n_per <- 60L
  x1 <- c(rnorm(n_per, 0, 0.2), rnorm(n_per, 5, 0.2), rnorm(n_per, -5, 0.2))
  x2 <- c(rnorm(n_per, 0, 0.2), rnorm(n_per, 5, 0.2), rnorm(n_per, -5, 0.2))
  x1[c(1L, 75L)] <- NA_real_

  pts_xy <- cbind(
    x = seq(500000, by = 100, length.out = 3L * n_per),
    y = seq(4800000, by = 100, length.out = 3L * n_per)
  )
  atts <- data.frame(
    site_id = paste0("S", seq_len(3L * n_per)),
    b1 = x1,
    b2 = x2,
    stringsAsFactors = FALSE
  )
  v_pts <- terra::vect(pts_xy, atts = atts, crs = "EPSG:32610")

  res <- voroclust(
    v_pts,
    radius = 0.7,
    vars = c("b1", "b2"),
    seed = 77L,
    return_model = TRUE
  )

  # Input SpatVector must not be mutated
  expect_false("cluster" %in% names(v_pts))
  expect_true("cluster" %in% names(res$vectors))
  expect_equal(res$model$n_clusters, 3L)
  expect_true(all(is.na(res$vectors$cluster[c(1L, 75L)])))
  expect_setequal(unique(stats::na.omit(res$vectors$cluster)), 1:3)

  # Predict onto new SpatVector (including NA row and outlier)
  new_xy <- cbind(x = c(500000, 500100, 500200), y = c(4800000, 4800100, 4800200))
  new_atts <- data.frame(b1 = c(0.05, NA_real_, 100.0), b2 = c(-0.02, 5.0, 100.0))
  v_new <- terra::vect(new_xy, atts = new_atts, crs = "EPSG:32610")

  v_pred <- predict(res$model, v_new, max_dist = 1.0, return_distance = TRUE)
  expect_s4_class(v_pred, "SpatVector")
  expect_false("cluster" %in% names(v_new))
  expect_true(all(c("cluster", "voronoi_dist") %in% names(v_pred)))
  expect_true(is.na(v_pred$cluster[2L]))
  expect_equal(v_pred$cluster[3L], 0L)
  expect_gt(v_pred$voronoi_dist[3L], 1.0)

  # Sphere extraction from SpatVector model
  sv_sph <- as_spatvector(res$model)
  expect_s4_class(sv_sph, "SpatVector")
  expect_true(terra::same.crs(sv_sph, v_pts))

  # Polygon SpatVector support via centroids
  v_poly <- terra::buffer(v_pts[1:120], width = 20)
  v_poly_cl <- voroclust(v_poly, radius = 0.7, vars = c("b1", "b2"), seed = 77L, return_model = TRUE)
  expect_equal(v_poly_cl$model$n_clusters, 2L)
  expect_s4_class(as_spatvector(v_poly_cl$model), "SpatVector")
})

test_that("memory budget guard triggers cleanly when raster footprint exceeds budget", {
  fix <- make_synthetic_raster(nrow = 20L, ncol = 20L, nlyr = 4L, seed = 9L)
  expect_gt(estimate_voroclust_memory(1e7, 50, "auto"), 1e9)

  # Extremely tiny fraction forces the budget guard on any machine with finite free_RAM()
  if (is.finite(terra::free_RAM())) {
    expect_error(
      voroclust(fix$raster, radius = 0.7, max_mem_fraction = 1e-9),
      "exceeds"
    )
  }
})
