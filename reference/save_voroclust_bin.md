# Save a VoroClust Sphere Cover (and Optional k-d Tree) to Binary Files

Persists the precomputed VoroClust sphere cover (and optionally the data
k-d tree) using VoroClust's native `.bin` format alongside a lightweight
`_meta.rds` sidecar storing scaling parameters, feature names, and
spatial metadata. Reloading with
[`load_voroclust_bin()`](https://bafuentes.github.io/voroclustr/reference/load_voroclust_bin.md)
skips the expensive sphere cover generation stage so `detail_ceiling`,
`descent_limit`, `max_clusters`, and `noise_threshold` can be tuned
across R sessions.

## Usage

``` r
save_voroclust_bin(object, prefix, save_tree = TRUE, overwrite = FALSE)
```

## Arguments

- object:

  A live `voroclust_cover` or `voroclust_model` object.

- prefix:

  File path prefix (without extension). Creates `<prefix>_spheres.bin`,
  `<prefix>_meta.rds`, and optionally `<prefix>_tree.bin`.

- save_tree:

  Logical; if `TRUE` (default) and the cover was constructed with an
  active data k-d tree, also writes `<prefix>_tree.bin`.

- overwrite:

  Logical; if `FALSE` (default), errors if any target output file
  already exists.

## Value

Invisibly returns a named list with paths `spheres`, `tree` (or `NULL`),
and `meta`.
