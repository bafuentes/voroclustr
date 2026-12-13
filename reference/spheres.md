# Extract Sphere Cover Metadata

Returns a data frame describing each sphere center in the fitted
VoroClust cover, including its 1-based index into the original input
observations, interior point count, border status (`enabled`), active
status, and assigned cluster ID.

## Usage

``` r
spheres(x, ...)

# S3 method for class 'voroclust_model'
spheres(x, ...)
```

## Arguments

- x:

  A `voroclust_model` object.

- ...:

  Additional arguments passed to methods.

## Value

A `data.frame` of sphere metadata.
