# Scalable Density-Based Clustering with VoroClust

Fits the VoroClust sphere-cover density-based clustering algorithm
(Winovich et al., 2026) to tabular matrices, data frames, or `terra`
`SpatRaster` and `SpatVector` objects. For larger-than-memory rasters,
specify `sample` to fit the sphere cover on a representative sample and
classify the full scene block-by-block through the OpenMP Voronoi k-d
tree.

## Usage

``` r
voroclust(x, ...)

# S3 method for class 'matrix'
voroclust(
  x,
  radius,
  detail_ceiling = 0.85,
  descent_limit = 0.15,
  max_clusters = NULL,
  noise_threshold = NULL,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  seed = NULL,
  threads = 1L,
  use_data_tree = "auto",
  zero_based = FALSE,
  verbose = FALSE,
  ...
)

# S3 method for class 'data.frame'
voroclust(
  x,
  radius,
  detail_ceiling = 0.85,
  descent_limit = 0.15,
  max_clusters = NULL,
  noise_threshold = NULL,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  seed = NULL,
  threads = 1L,
  use_data_tree = "auto",
  zero_based = FALSE,
  verbose = FALSE,
  ...
)

# S3 method for class 'SpatRaster'
voroclust(
  x,
  radius,
  detail_ceiling = 0.85,
  descent_limit = 0.15,
  max_clusters = NULL,
  noise_threshold = NULL,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  sample = NULL,
  sample_method = c("regular", "random"),
  scale_scope = c("auto", "global", "sample"),
  max_dist = NULL,
  return_distance = FALSE,
  dist_layer_name = "voronoi_dist",
  chunk_rows = NULL,
  seed = NULL,
  threads = 1L,
  use_data_tree = "auto",
  zero_based = FALSE,
  noise_as_na = FALSE,
  layer_name = "cluster",
  filename = "",
  overwrite = FALSE,
  wopt = list(),
  max_mem_fraction = 0.75,
  return_model = FALSE,
  verbose = FALSE,
  ...
)

# S3 method for class 'SpatVector'
voroclust(
  x,
  radius,
  vars = NULL,
  detail_ceiling = 0.85,
  descent_limit = 0.15,
  max_clusters = NULL,
  noise_threshold = NULL,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  seed = NULL,
  threads = 1L,
  use_data_tree = "auto",
  zero_based = FALSE,
  noise_as_na = FALSE,
  col_name = "cluster",
  return_model = FALSE,
  verbose = FALSE,
  ...
)
```

## Arguments

- x:

  Input data (`matrix`, `data.frame`,
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html),
  or
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)).

- ...:

  Additional arguments passed to S3 methods.

- radius:

  Strictly positive Euclidean sphere radius.

- detail_ceiling:

  Numeric in `[0, 1]` controlling valley separation during propagation
  (default `0.85`).

- descent_limit:

  Numeric in `[0, 1]` controlling relative density floor for border
  spheres (default `0.15`).

- max_clusters:

  Optional positive integer capping active clusters. Mutually exclusive
  with `noise_threshold`.

- noise_threshold:

  Optional numeric in `[0, 1]` flagging the smallest clusters up to this
  cumulative fraction as noise. Mutually exclusive with `max_clusters`.

- scale:

  Feature scaling applied prior to clustering: `none`, `zscore` (mean /
  SD), `minmax` (min / range), `iqr` (median / IQR), or `mad` (median /
  Gaussian-consistent MAD, `1.4826 * median(|x - med|)`).

- seed:

  Optional positive integer RNG seed. If `NULL`, draws from R's active
  RNG stream (honoring
  [`set.seed()`](https://rdrr.io/r/base/Random.html)).

- threads:

  Integer thread count (`1L` serial; `<= 0L` all OpenMP cores).

- use_data_tree:

  `auto` (`D <= 100`), `yes` / `TRUE`, or `no` / `FALSE`.

- zero_based:

  Logical; `FALSE` (default) uses 1-based contiguous cluster IDs
  (`1..K`) and `0L` for noise while inheriting input `NA`s as
  `NA_integer_`.

- verbose:

  Logical; print C++ stage timings.

- sample:

  For `SpatRaster`, optional out-of-core sample size (positive integer
  cell count `>= 1` or fraction in `(0, 1)`). When non-`NULL`, VoroClust
  fits on the sample and streams the full raster through Voronoi
  prediction.

- sample_method:

  For sampled `SpatRaster` mode, `regular` (default) or `random`.

- scale_scope:

  For sampled `SpatRaster` mode when `scale != "none`, `auto` (default:
  uses exact out-of-core `global` statistics for `zscore`/`minmax` and
  `sample` statistics for `iqr`/`mad`), `global` (exact out-of-core;
  supported only for `zscore` and `minmax`), or `sample` (computed from
  the drawn complete-case sample).

- max_dist:

  For sampled `SpatRaster` mode, optional Euclidean distance cutoff (in
  scaled feature space) beyond which pixels are assigned the noise label
  (or `NA` if `noise_as_na = TRUE`).

- return_distance:

  For sampled `SpatRaster` mode, if `TRUE`, returns a 2-layer
  `SpatRaster` with nearest-sphere Euclidean distance as layer 2.

- dist_layer_name:

  Layer name for the distance band when `return_distance = TRUE`
  (default `voronoi_dist`).

- chunk_rows:

  Optional positive integer overriding block row count during streamed
  `SpatRaster` prediction.

- noise_as_na:

  Logical; for `SpatRaster` and `SpatVector`, converts noise assignments
  (`0L` or `-1L`) to `NA_integer_` in the geospatial output.

- layer_name:

  For `SpatRaster`, output layer and RAT category column name (default
  `cluster`).

- filename:

  For `SpatRaster`, optional output file path for GeoTIFF or other
  GDAL-supported raster formats.

- overwrite:

  Logical; overwrite existing `filename` if `TRUE`.

- wopt:

  Optional list of GDAL/terra writing options.

- max_mem_fraction:

  For `SpatRaster`, maximum fraction of available RAM allowed for
  fitting (default `0.75`).

- return_model:

  Logical; for `SpatRaster` / `SpatVector`, if `TRUE` returns a list
  containing both the geospatial output and the fitted
  `voroclust_model`.

- vars:

  For `SpatVector`, character vector of numeric attribute columns to
  cluster on (`NULL` uses all numeric/integer columns).

- col_name:

  For `SpatVector`, attribute column name added to the output vector
  (default `cluster`).

## Value

A `voroclust_model` for `matrix`/`data.frame`; a categorical
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
(or `list(clusters = ..., model = ...)`) for `SpatRaster`; a
[`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)
(or `list(vectors = ..., model = ...)`) for `SpatVector`.
