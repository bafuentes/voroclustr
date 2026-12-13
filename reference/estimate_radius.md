# Estimate Candidate Sphere Radii for VoroClust

Computes empirical `k`-nearest-neighbor and pairwise Euclidean distance
quantiles on a deterministic subsample of valid observations (optionally
scaled identically to
[`voroclust()`](https://bafuentes.github.io/voroclustr/reference/voroclust.md)
to suggest a practical starting range for the `radius` parameter.

## Usage

``` r
estimate_radius(x, ...)

# S3 method for class 'matrix'
estimate_radius(
  x,
  k = 10L,
  sample_size = 2000L,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  seed = NULL,
  ...
)

# S3 method for class 'data.frame'
estimate_radius(
  x,
  k = 10L,
  sample_size = 2000L,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  seed = NULL,
  ...
)

# S3 method for class 'SpatRaster'
estimate_radius(
  x,
  k = 10L,
  sample_size = 2000L,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  sample_method = c("regular", "random"),
  scale_scope = c("auto", "global", "sample"),
  seed = NULL,
  ...
)

# S3 method for class 'SpatVector'
estimate_radius(
  x,
  vars = NULL,
  k = 10L,
  sample_size = 2000L,
  scale = c("none", "zscore", "minmax", "iqr", "mad"),
  seed = NULL,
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

- k:

  Positive integer neighbor order used for local neighborhood distance
  quantiles (default `10L`). Automatically clamped to `n_sample - 1L` if
  the sample is smaller than `k + 1L`.

- sample_size:

  Maximum number of valid observations used to compute exact pairwise
  distances (default `2000L`).

- scale:

  Feature scaling method applied prior to distance calculation: `none`,
  `zscore` (mean / SD), `minmax` (min / range), `iqr` (median / IQR), or
  `mad` (median / Gaussian-consistent MAD,
  `1.4826 * median(|x - med|)`).

- seed:

  Optional integer seed for reproducible subsampling without mutating
  the caller's global RNG state.

- sample_method:

  For `SpatRaster` inputs, sampling method passed to
  [`terra::spatSample()`](https://rspatial.github.io/terra/reference/sample.html):
  `regular` (default) or `random`.

- scale_scope:

  For `SpatRaster` inputs when `scale != "none`, controls where scaling
  parameters are estimated: `auto` (default: uses exact out-of-core
  `global` statistics for `zscore`/`minmax` and `sample` statistics for
  `iqr`/`mad`), `global` (exact out-of-core; supported only for `zscore`
  and `minmax`), or `sample` (computed from the drawn subsample).

- vars:

  For `SpatVector` inputs, character vector of numeric attribute columns
  (`NULL` uses all numeric/integer columns).

## Value

An S3 object of class `voroclust_radius_estimate` containing:

- `candidates`:

  Named numeric vector (`fine`, `moderate`, `coarse`) corresponding to
  the 50th, 75th, and 90th percentiles of `k`-NN distances.

- `knn_quantiles`:

  Quantiles of `k`-NN distances.

- `pairwise_quantiles`:

  Lower/median quantiles of pairwise distances.

- `knn_distances`:

  Numeric vector of per-point `k`-NN distances.

- `k`, `n_sample`, `n_dim`, `scale`, `scaling`:

  Diagnostic metadata.
