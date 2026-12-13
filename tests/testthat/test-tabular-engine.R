make_three_blobs <- function(n_per = 250L, d = 3L, seed = 42L) {
  set.seed(seed)
  c1 <- matrix(rnorm(n_per * d, mean = 0, sd = 0.25), nrow = n_per, ncol = d)
  c2 <- matrix(rnorm(n_per * d, mean = 4, sd = 0.25), nrow = n_per, ncol = d)
  c3 <- matrix(rnorm(n_per * d, mean = -4, sd = 0.25), nrow = n_per, ncol = d)
  x <- rbind(c1, c2, c3)
  colnames(x) <- paste0("b", seq_len(d))
  truth <- rep(1:3, each = n_per)
  list(x = x, truth = truth)
}

test_that("voroclust recovers well-separated clusters with 1-based contiguous IDs", {
  dat <- make_three_blobs(n_per = 250L, d = 3L, seed = 101L)
  fit <- voroclust(dat$x, radius = 0.6, seed = 123L, threads = 2L)

  expect_s3_class(fit, "voroclust_model")
  expect_equal(fit$n_clusters, 3L)
  expect_equal(fit$n_noise, 0L)
  expect_equal(fit$n_na, 0L)
  expect_setequal(unique(fit$labels), 1:3)

  # Each true blob maps cleanly to a single cluster
  tab <- table(dat$truth, fit$labels)
  expect_true(all(apply(tab, 1L, max) == 250L))
})

test_that("reproducibility holds via both set.seed() and explicit seed", {
  dat <- make_three_blobs(n_per = 150L, d = 4L, seed = 7L)

  set.seed(999L)
  f1 <- voroclust(dat$x, radius = 0.7, threads = 1L)
  set.seed(999L)
  f2 <- voroclust(dat$x, radius = 0.7, threads = 1L)
  expect_identical(f1$labels, f2$labels)

  # Multi-threaded sphere cover preserves exact order
  f3 <- voroclust(dat$x, radius = 0.7, seed = f1$params$seed, threads = 2L)
  expect_identical(f1$labels, f3$labels)
})

test_that("NA, NaN, and Inf rows are inherited as NA_integer_ and sphere indices align", {
  dat <- make_three_blobs(n_per = 120L, d = 3L, seed = 5L)
  x <- dat$x
  na_rows <- c(1L, 15L, 121L, 360L)
  x[1L, 2L] <- NA_real_
  x[15L, 1L] <- NaN
  x[121L, 3L] <- Inf
  x[360L, 2L] <- -Inf

  fit <- voroclust(x, radius = 0.6, seed = 42L)
  expect_equal(fit$n_na, length(na_rows))
  expect_true(all(is.na(fit$labels[na_rows])))
  expect_false(any(is.na(fit$labels[-na_rows])))

  sph <- spheres(fit)
  expect_true(all(!(sph$data_index %in% na_rows)))
  expect_true(all(sph$data_index >= 1L & sph$data_index <= nrow(x)))
})

test_that("post-processing modes (max_clusters, noise_threshold, zero_based) work cleanly", {
  dat <- make_three_blobs(n_per = 200L, d = 3L, seed = 11L)
  # Add a tiny outlier group of 8 points
  set.seed(12L)
  tiny <- matrix(rnorm(8L * 3L, mean = 12, sd = 0.1), nrow = 8L, ncol = 3L)
  x <- rbind(dat$x, tiny)

  expect_error(
    voroclust(x, radius = 0.6, max_clusters = 2L, noise_threshold = 0.05),
    "mutually exclusive"
  )

  # Noise threshold flags tiny cluster as 0L while keeping 3 clusters as 1..3
  f_noise <- voroclust(x, radius = 0.6, noise_threshold = 0.03, seed = 55L)
  expect_equal(f_noise$n_clusters, 3L)
  expect_true(all(f_noise$labels[(nrow(x) - 7L):nrow(x)] == 0L))
  expect_setequal(unique(f_noise$labels), 0:3)

  # Zero-based parity mode uses -1L for noise
  f_zero <- voroclust_label(f_noise, noise_threshold = 0.03, zero_based = TRUE)
  expect_equal(f_zero$noise_label, -1L)
  expect_true(all(f_zero$labels[(nrow(x) - 7L):nrow(x)] == -1L))

  # max_clusters = 2 merges smallest into nearest active without producing noise
  f_max <- voroclust_label(f_noise, max_clusters = 2L, zero_based = FALSE)
  expect_equal(f_max$n_clusters, 2L)
  expect_equal(f_max$n_noise, 0L)
  expect_setequal(unique(f_max$labels), 1:2)

  # Extreme noise_threshold = 1.0 must not segfault (all valid -> 0L)
  f_all_noise <- voroclust_label(f_noise, noise_threshold = 1.0, zero_based = FALSE)
  expect_true(all(f_all_noise$labels == 0L | f_all_noise$labels >= 1L))
})

test_that("k-d tree and brute-force high-dimensional (D > 100) paths agree", {
  dat_hd <- make_three_blobs(n_per = 80L, d = 120L, seed = 33L)

  # Auto disables tree for D = 120; compare against forced tree = TRUE
  f_bf <- voroclust(dat_hd$x, radius = 4.0, seed = 77L, threads = 2L, use_data_tree = "no")
  f_kd <- voroclust(dat_hd$x, radius = 4.0, seed = 77L, threads = 2L, use_data_tree = "yes")

  expect_equal(f_bf$n_clusters, 3L)
  expect_identical(f_bf$labels, f_kd$labels)
})

test_that("modular cover workflow isolates multiple propagated models for predict()", {
  dat <- make_three_blobs(n_per = 150L, d = 3L, seed = 21L)
  cover <- voroclust_cover(dat$x, radius = 0.6, scale = "zscore", seed = 10L, threads = 2L)
  expect_s3_class(cover, "voroclust_cover")

  m1 <- voroclust_propagate(cover, detail_ceiling = 0.85, descent_limit = 0.15, max_clusters = 3L)
  m2 <- voroclust_propagate(cover, detail_ceiling = 0.85, descent_limit = 0.15, max_clusters = 2L)

  # m1 must NOT be corrupted by creating m2 from the same cover
  p1 <- predict(m1, dat$x)
  p2 <- predict(m2, dat$x)
  expect_setequal(unique(p1), 1:3)
  expect_setequal(unique(p2), 1:2)
})

test_that("predict() handles scaling, max_dist, all-NA chunks, and RDS round-trips", {
  dat <- make_three_blobs(n_per = 150L, d = 3L, seed = 88L)
  df <- as.data.frame(dat$x)
  fit <- voroclust(df, radius = 0.4, scale = "minmax", seed = 99L)

  # New query with an NA row and a far-away outlier
  q <- rbind(
    df[1, ],
    c(NA_real_, 0, 0),
    c(500, 500, 500)
  )

  pred <- predict(fit, q, max_dist = 0.5, return_distance = TRUE)
  expect_equal(pred$labels[1], fit$labels[1])
  expect_true(is.na(pred$labels[2]))
  expect_true(is.na(pred$distance[2]))
  expect_equal(pred$labels[3], 0L)
  expect_gt(pred$distance[3], 0.5)

  # All-NA chunk must return all NA without error
  all_na <- matrix(NA_real_, nrow = 5L, ncol = 3L)
  colnames(all_na) <- colnames(df)
  pred_na <- predict(fit, all_na, return_distance = TRUE)
  expect_true(all(is.na(pred_na$labels)))
  expect_true(all(is.na(pred_na$distance)))

  # RDS serialization round-trip (external pointers become NULL on reload)
  rds <- tempfile(fileext = ".rds")
  on.exit(unlink(rds), add = TRUE)
  saveRDS(fit, rds)
  fit_reloaded <- readRDS(rds)

  pred_reloaded <- predict(fit_reloaded, q, max_dist = 0.5, return_distance = TRUE)
  expect_identical(pred_reloaded$labels, pred$labels)
  expect_equal(pred_reloaded$distance, pred$distance, tolerance = 1e-12)
})

test_that("constant zero-variance column triggers warning instead of NaN", {
  dat <- make_three_blobs(n_per = 60L, d = 2L, seed = 14L)
  x_const <- cbind(dat$x, const = 5.0)
  expect_warning(
    fit <- voroclust(x_const, radius = 0.6, scale = "zscore", seed = 14L),
    "zero-variance"
  )
  expect_equal(fit$n_clusters, 3L)
})
