# Reload a Saved VoroClust Binary Sphere Cover

Reconstructs a live `voroclust_cover` object from binary files
previously written by
[`save_voroclust_bin()`](https://bafuentes.github.io/voroclustr/reference/save_voroclust_bin.md),
paired with the original input data `x`. Sphere selection and interior
point counting are skipped completely; only the sphere connectivity
graph is rebuilt so
[`voroclust_propagate()`](https://bafuentes.github.io/voroclustr/reference/voroclust_propagate.md)
can run immediately.

## Usage

``` r
load_voroclust_bin(
  x,
  prefix,
  threads = NULL,
  load_tree = FALSE,
  verbose = FALSE
)
```

## Arguments

- x:

  The original input data (`matrix`, `data.frame`,
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html),
  or
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html))
  used when saving the cover.

- prefix:

  File path prefix passed to
  [`save_voroclust_bin()`](https://bafuentes.github.io/voroclustr/reference/save_voroclust_bin.md).

- threads:

  Optional integer thread count (defaults to the saved cover's
  `threads`).

- load_tree:

  Logical; if `TRUE` and `<prefix>_tree.bin` exists, loads the saved
  binary k-d tree. Default `FALSE` skips k-d tree loading since
  preloaded spheres do not require the data tree for propagation.

- verbose:

  Logical; print C++ stage timings.

## Value

A live `voroclust_cover` S3 object ready for
[`voroclust_propagate()`](https://bafuentes.github.io/voroclustr/reference/voroclust_propagate.md).
