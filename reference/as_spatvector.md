# Extract VoroClust Sphere Centers as a Spatial Point SpatVector

Converts the sphere cover centers from a spatially fitted
`voroclust_model` (`SpatRaster` or `SpatVector`) into a point
[`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)
with the original CRS and sphere metadata attributes (`sphere_id`,
`data_index`, `count`, `enabled`, `active`, `cluster_id`, and `cell` for
rasters).

## Usage

``` r
as_spatvector(x, ...)

# S3 method for class 'voroclust_model'
as_spatvector(x, only_enabled = FALSE, only_active = FALSE, ...)
```

## Arguments

- x:

  A `voroclust_model` fitted on a `SpatRaster` or `SpatVector`.

- ...:

  Additional arguments passed to methods.

- only_enabled:

  Logical; if `TRUE`, retains only non-border spheres
  (`enabled == TRUE`).

- only_active:

  Logical; if `TRUE`, retains only spheres belonging to active clusters
  (`active == TRUE`).

## Value

A point
[`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html).
