# Predict Cluster Membership Using a Fitted VoroClust Model

Assigns new observations (`matrix`, `data.frame`,
[`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html),
or
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html))
to the cluster of their nearest enabled Voronoi sphere center using the
balanced k-d tree. `SpatRaster` inputs are processed out-of-core
block-by-block with OpenMP parallelism and optional direct disk writing.
Models reloaded across R sessions via
[`base::readRDS()`](https://rdrr.io/r/base/readRDS.html) reconstruct
their C++ k-d tree from the stored Voronoi sphere centers.

## Usage

``` r
# S3 method for class 'voroclust_model'
predict(
  object,
  newdata,
  max_dist = NULL,
  return_distance = FALSE,
  threads = NULL,
  noise_as_na = FALSE,
  layer_name = "cluster",
  dist_layer_name = "voronoi_dist",
  filename = "",
  overwrite = FALSE,
  wopt = list(),
  chunk_rows = NULL,
  col_name = "cluster",
  dist_col_name = "voronoi_dist",
  ...
)
```

## Arguments

- object:

  A `voroclust_model` object.

- newdata:

  A numeric `matrix`, `data.frame`,
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html),
  or
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  containing the same features as the fitted model. Rows/cells with
  `NA`, `NaN`, or `Inf` are returned as `NA_integer_`.

- max_dist:

  Optional positive numeric Euclidean distance threshold (in the model's
  scaled feature space). Observations farther than `max_dist` from all
  enabled sphere centers are assigned the model's noise label (`0L`, or
  `-1L` when `zero_based = TRUE`, or `NA` if `noise_as_na = TRUE`).

- return_distance:

  Logical; if `TRUE`, also returns the Euclidean distance to the nearest
  enabled sphere center (as a 2nd raster layer for `SpatRaster`, a
  column for `SpatVector`, or a list element for tables).

- threads:

  Optional integer thread count (defaults to the fitted model's
  `threads`).

- noise_as_na:

  Logical; for geospatial outputs, converts noise labels to
  `NA_integer_`.

- layer_name:

  For `SpatRaster`, output cluster layer and RAT column name (default
  `cluster`).

- dist_layer_name:

  For `SpatRaster` with `return_distance = TRUE`, name of the distance
  layer (default `voronoi_dist`).

- filename:

  For `SpatRaster`, optional output file path for chunked disk writing.

- overwrite:

  Logical; overwrite existing `filename` if `TRUE`.

- wopt:

  Optional list of GDAL/terra writing options.

- chunk_rows:

  Optional positive integer capping rows processed per chunk during
  `SpatRaster` streaming.

- col_name:

  For `SpatVector`, column name for predicted cluster IDs (default
  `cluster`).

- dist_col_name:

  For `SpatVector` with `return_distance = TRUE`, column name for
  nearest-sphere distances (default `voronoi_dist`).

- ...:

  Additional arguments reserved for S3 method compatibility.

## Value

For `matrix`/`data.frame`: an integer vector of cluster assignments (or
`list(labels = ..., distance = ...)` when `return_distance = TRUE`). For
`SpatVector`: a deep-copied
[`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html).
For `SpatRaster`: a 1-layer categorical
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
(or 2-layer `SpatRaster` when `return_distance = TRUE`).

## Details

Compatible with both `predict(model, raster, ...)` (native streamed C++
pipeline with raster attribute tables and optional distance layer) and
[`terra::predict()`](https://rspatial.github.io/terra/reference/predict.html)
(`terra::predict(raster, model, ...)`).
