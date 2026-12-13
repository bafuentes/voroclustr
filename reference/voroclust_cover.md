# Build a VoroClust Sphere Cover and Connectivity Graph (Stages 1-3)

Constructs the balanced k-d tree (when enabled), maximal sphere cover of
radius `radius`, interior point counts, and sphere overlap graph.
Because sphere cover generation depends only on `radius` and `seed`, the
returned `voroclust_cover` object can be reused across rapid calls to
[`voroclust_propagate()`](https://bafuentes.github.io/voroclustr/reference/voroclust_propagate.md)
to tune `detail_ceiling`, `descent_limit`, `max_clusters`, and
`noise_threshold`.

## Usage

``` r
voroclust_cover(x, ...)

# S3 method for class 'matrix'
voroclust_cover(
  x,
  radius,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  seed = NULL,
  threads = 1L,
  use_data_tree = "auto",
  tree_file = "",
  spheres_file = "",
  verbose = FALSE,
  ...
)

# S3 method for class 'data.frame'
voroclust_cover(
  x,
  radius,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  seed = NULL,
  threads = 1L,
  use_data_tree = "auto",
  tree_file = "",
  spheres_file = "",
  verbose = FALSE,
  ...
)

# S3 method for class 'SpatRaster'
voroclust_cover(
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
  ...
)

# S3 method for class 'SpatVector'
voroclust_cover(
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
  ...
)
```

## Arguments

- x:

  Input data: a numeric `matrix`, `data.frame`,
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html),
  or
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html).
  Rows/cells containing `NA`, `NaN`, or `Inf` are excluded during
  clustering and preserved as `NA_integer_` in output labels.

- ...:

  Additional arguments passed to S3 methods.

- radius:

  Strictly positive Euclidean sphere radius.

- scale:

  Feature scaling method applied prior to clustering: none, zscore (mean
  / SD), minmax (min / range), iqr (median / IQR), or mad (median /
  Gaussian-consistent MAD, `1.4826 * median(|x - med|)`).

- seed:

  Optional positive integer RNG seed. When `NULL`, a seed is drawn from
  R's active RNG stream so standard
  [`set.seed()`](https://rdrr.io/r/base/Random.html)guarantees
  reproducibility.

- threads:

  Number of threads for parallel execution (`1L` for serial; `<= 0L`
  uses all detected OpenMP cores).

- use_data_tree:

  Controls whether the k-d tree is used for interior point counting:
  auto (uses k-d tree when `D <= 100`), yes / `TRUE`, or no / `FALSE`.

- tree_file:

  Optional path to a precomputed VoroClust binary k-d tree (`.bin`).

- spheres_file:

  Optional path to a precomputed VoroClust binary sphere cover (`.bin`).

- verbose:

  Logical; if `TRUE`, prints stage timings from C++.

- sample:

  For `SpatRaster` inputs, optional sample size (positive integer count
  `>= 1` or fraction in `(0, 1)`) drawn out-of-core via
  [`terra::spatSample()`](https://rspatial.github.io/terra/reference/sample.html).
  When `NULL` (default), all raster cells are processed in memory.

- sample_method:

  For sampled `SpatRaster` inputs, sampling design passed to
  [`terra::spatSample()`](https://rspatial.github.io/terra/reference/sample.html):
  regular (default) or random.

- scale_scope:

  For sampled `SpatRaster` inputs when `scale != "none"`, controls where
  scaling parameters are estimated: auto (default: uses exact
  out-of-core global statistics for zscore/minmax and sample statistics
  for iqr/mad), global (exact out-of-core via
  [`terra::global()`](https://rspatial.github.io/terra/reference/global.html)
  or
  [`terra::minmax()`](https://rspatial.github.io/terra/reference/minmax.html);
  supported only for zscore and minmax), or sample (computed from the
  drawn complete-case sample).

- max_mem_fraction:

  For `SpatRaster` inputs, maximum fraction of available RAM allowed for
  fitting (default `0.75`).

- vars:

  For `SpatVector` inputs, character vector of attribute column names to
  cluster on. When `NULL` (default), all numeric/integer columns are
  used.

## Value

An S3 object of class voroclust_cover.
