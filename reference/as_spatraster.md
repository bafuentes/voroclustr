# Materialize a VoroClust Model as a SpatRaster

Converts cluster assignments from a `voroclust_model` fitted on a full
(multi-layer)
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
into a single-layer `SpatRaster`, preserving CRS, extent, resolution,
and input `NA` masks.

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

  Character scalar naming the output raster layer (default `cluster`).

- filename:

  Optional output file path passed to
  [`terra::writeRaster()`](https://rspatial.github.io/terra/reference/writeRaster.html).

- overwrite:

  Logical; overwrite existing `filename` if `TRUE`.

- wopt:

  Optional list of additional writing options passed to
  [`terra::writeRaster()`](https://rspatial.github.io/terra/reference/writeRaster.html).

## Value

A single-layer
[`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
of integer type.

## Examples

``` r
library(terra)

r <- rast(
  logo_path <- system.file("ex/logo.tif", package = "terra")
)
vc_cover <- voroclust_cover(
  r, radius = 20, seed = 333
)
vc_prop <- voroclust_propagate(
  vc_cover, detail_ceiling = 0.55, descent_limit = 0.10, noise_threshold = 0.01
)
vc_rast <- as_spatraster(
  vc_prop, r
)

plot(vc_rast)

```
