test_that("estimate_radius works across matrix, data.frame, SpatRaster, and SpatVector", {
  set.seed(101L)
  x <- rbind(
    matrix(rnorm(120L * 3L, mean = 0, sd = 0.2), ncol = 3L),
    matrix(rnorm(120L * 3L, mean = 5, sd = 0.2), ncol = 3L)
  )
  colnames(x) <- c("b1", "b2", "b3")
  x[c(1L, 10L), 2L] <- NA_real_

  est_mat <- estimate_radius(x, k = 8L, sample_size = 150L, scale = "zscore", seed = 42L)
  expect_s3_class(est_mat, "voroclust_radius_estimate")
  expect_equal(names(est_mat$candidates), c("fine", "moderate", "coarse"))
  expect_true(all(is.finite(est_mat$candidates) & est_mat$candidates > 0))
  expect_true(est_mat$candidates["fine"] <= est_mat$candidates["moderate"])
  expect_true(est_mat$candidates["moderate"] <= est_mat$candidates["coarse"])

  # Deterministic reproducibility via seed without altering caller RNG
  set.seed(77L)
  u_ref <- runif(2L)
  set.seed(77L)
  est_mat2 <- estimate_radius(x, k = 8L, sample_size = 150L, scale = "zscore", seed = 42L)
  expect_identical(runif(2L), u_ref)
  expect_identical(est_mat$candidates, est_mat2$candidates)

  # Using moderate candidate radius cleanly recovers the 2 clusters
  fit <- voroclust(x, radius = est_mat$candidates["moderate"], scale = "zscore", seed = 11L)
  expect_equal(fit$n_clusters, 2L)

  # Smoke test print() and plot() without creating Rplots.pdf
  expect_output(print(est_mat), "Candidate radii")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(est_mat))

  # SpatRaster and SpatVector methods
  r <- terra::rast(nrows = 16L, ncols = 15L, nlyrs = 3L, crs = "EPSG:32610")
  names(r) <- colnames(x)
  terra::values(r) <- x
  est_r <- estimate_radius(r, k = 8L, sample_size = 150L, scale = "zscore", seed = 42L)
  expect_s3_class(est_r, "voroclust_radius_estimate")
  expect_true(all(est_r$candidates > 0))

  xy <- cbind(seq_len(nrow(x)), seq_len(nrow(x)))
  v <- terra::vect(xy, atts = as.data.frame(x), crs = "EPSG:32610")
  est_v <- estimate_radius(v, vars = colnames(x), k = 8L, sample_size = 150L, scale = "minmax", seed = 42L)
  expect_s3_class(est_v, "voroclust_radius_estimate")
  expect_true(all(est_v$candidates > 0))
})

test_that("estimate_radius handles duplicate observations and small k clamping safely", {
  set.seed(12L)
  x_dup <- rbind(
    matrix(rep(c(0, 0), 25L), ncol = 2L, byrow = TRUE),
    matrix(rnorm(15L * 2L, mean = 3, sd = 0.2), ncol = 2L)
  )
  expect_warning(
    est_dup <- estimate_radius(x_dup, k = 5L, sample_size = 40L, seed = 1L),
    "Duplicate feature rows"
  )
  expect_true(all(est_dup$candidates > 0))
  expect_true(est_dup$candidates["fine"] <= est_dup$candidates["moderate"])
  expect_true(est_dup$candidates["moderate"] <= est_dup$candidates["coarse"])

  expect_warning(
    est_small <- estimate_radius(x_dup[26:30, , drop = FALSE], k = 10L, sample_size = 5L),
    "clamping k"
  )
  expect_equal(est_small$k, 4L)
})

test_that("save_voroclust_bin and load_voroclust_bin preserve exact labels for matrix and sampled SpatRaster", {
  set.seed(55L)
  x <- rbind(
    matrix(rnorm(120L * 3L, mean = 0, sd = 0.2), ncol = 3L),
    matrix(rnorm(120L * 3L, mean = 4, sd = 0.2), ncol = 3L),
    matrix(rnorm(120L * 3L, mean = -4, sd = 0.2), ncol = 3L)
  )
  colnames(x) <- c("B1", "B2", "B3")
  x[c(2L, 125L), 1L] <- NA_real_

  cov <- voroclust_cover(x, radius = 0.6, scale = "zscore", seed = 19L, threads = 2L)
  mod_orig <- voroclust_propagate(cov, detail_ceiling = 0.85, descent_limit = 0.15, max_clusters = 3L)

  pref <- file.path(tempdir(), "vc_bin_mat_test")
  on.exit(unlink(paste0(pref, c("_spheres.bin", "_tree.bin", "_meta.rds"))), add = TRUE)

  paths <- save_voroclust_bin(cov, prefix = pref, save_tree = TRUE, overwrite = TRUE)
  expect_true(file.exists(paths$spheres))
  expect_true(file.exists(paths$tree))
  expect_true(file.exists(paths$meta))

  # Refuses overwrite when overwrite = FALSE
  expect_error(save_voroclust_bin(cov, prefix = pref, overwrite = FALSE), "already exist")

  # Reload without tree (fast path) and with tree
  cov_fast <- load_voroclust_bin(x, prefix = pref, load_tree = FALSE)
  cov_tree <- load_voroclust_bin(x, prefix = pref, load_tree = TRUE)
  mod_fast <- voroclust_propagate(cov_fast, detail_ceiling = 0.85, descent_limit = 0.15, max_clusters = 3L)
  mod_tree <- voroclust_propagate(cov_tree, detail_ceiling = 0.85, descent_limit = 0.15, max_clusters = 3L)

  expect_identical(mod_fast$labels, mod_orig$labels)
  expect_identical(mod_tree$labels, mod_orig$labels)

  # Dimension / valid-count mismatch guards prevent invalid C++ indexing
  expect_error(load_voroclust_bin(x[-1L, ], prefix = pref), "do not match")
  x_bad_na <- x
  x_bad_na[3L, 1L] <- NA_real_
  expect_error(load_voroclust_bin(x_bad_na, prefix = pref), "valid finite observations")

  # Sampled SpatRaster binary round-trip preserves exact sampled cell indices
  r <- terra::rast(nrows = 18L, ncols = 20L, nlyrs = 3L, crs = "EPSG:32610")
  names(r) <- colnames(x)
  terra::values(r) <- x

  cov_r <- voroclust_cover(r, radius = 0.6, scale = "zscore", sample = 200L, seed = 23L, threads = 2L)
  mod_r_orig <- voroclust_propagate(cov_r, max_clusters = 3L)

  pref_r <- file.path(tempdir(), "vc_bin_rast_test")
  on.exit(unlink(paste0(pref_r, c("_spheres.bin", "_tree.bin", "_meta.rds"))), add = TRUE)

  save_voroclust_bin(mod_r_orig, prefix = pref_r, save_tree = FALSE, overwrite = TRUE)
  cov_r_reload <- load_voroclust_bin(r[[c(3L, 1L, 2L)]], prefix = pref_r)
  mod_r_reload <- voroclust_propagate(cov_r_reload, max_clusters = 3L)

  expect_identical(mod_r_reload$labels, mod_r_orig$labels)
  expect_identical(
    as.integer(terra::values(predict(mod_r_reload, r), mat = FALSE)),
    as.integer(terra::values(predict(mod_r_orig, r), mat = FALSE))
  )
})
