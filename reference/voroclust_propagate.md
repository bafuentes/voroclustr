# Propagate Density-Peak Clusters on a VoroClust Sphere Cover (Stages 4-5)

Runs density-peak propagation and Voronoi labeling on a precomputed
`voroclust_cover` object without recomputing the k-d tree or sphere
cover.

## Usage

``` r
voroclust_propagate(
  cover,
  detail_ceiling = 0.85,
  descent_limit = 0.15,
  max_clusters = NULL,
  noise_threshold = NULL,
  zero_based = FALSE
)
```

## Arguments

- cover:

  A voroclust_cover object created by
  [`voroclust_cover()`](https://bafuentes.github.io/voroclustr/reference/voroclust_cover.md).

- detail_ceiling:

  Numeric in `[0, 1]` controlling valley detection during cluster
  propagation (default `0.85`).

- descent_limit:

  Numeric in `[0, 1]` controlling minimum relative density before
  disabling border spheres (default `0.15`).

- max_clusters:

  Optional positive integer capping the maximum number of active
  clusters. Mutually exclusive with `noise_threshold`.

- noise_threshold:

  Optional numeric in `[0, 1]` specifying the cumulative fraction of
  points in the smallest clusters labeled as noise. Mutually exclusive
  with `max_clusters`.

- zero_based:

  Logical; if `FALSE` (default), active clusters are contiguous 1-based
  integers (`1..K`) ordered by descending cluster size and noise is
  `0L`. If `TRUE`, raw upstream C++ labels (`0..K-1`, `-1L` noise) are
  returned. Original missing rows/cells are always `NA_integer_`.

## Value

An S3 object of class voroclust_model.
