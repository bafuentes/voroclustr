# Materialize a VoroClust Model as a Categorical SpatRaster

Converts cluster assignments from a `voroclust_model` fitted on a full
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
into a single-layer categorical `SpatRaster` with a Raster Attribute
Table (RAT), preserving CRS, extent, resolution, and input `NA` masks.

## Usage

``` r
as_spatraster(x, ...)

# S3 method for class 'voroclust_model'
as_spatraster(
  x,
  noise_as_na = FALSE,
  layer_name = "cluster",
  filename = "",
  overwrite = FALSE,
  wopt = list(),
  ...
)
```

## Arguments

- x:

  A `voroclust_model` fitted on a `SpatRaster`.

- ...:

  Additional arguments passed to methods.

- noise_as_na:

  Logical; if `TRUE`, converts noise pixels (`0L`, or `-1L` when
  `zero_based = TRUE`) to `NA_integer_`.

- layer_name:

  Character scalar naming the output raster layer and RAT category
  column (default `cluster`).

- filename:

  Optional output file path passed to
  [`terra::writeRaster()`](https://rspatial.github.io/terra/reference/writeRaster.html).

- overwrite:

  Logical; overwrite existing `filename` if `TRUE`.

- wopt:

  Optional list of additional writing options passed to
  [`terra::writeRaster()`](https://rspatial.github.io/terra/reference/writeRaster.html).

## Value

A single-layer categorical
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html).
