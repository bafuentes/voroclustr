# Estimate Peak Memory Footprint for In-Memory VoroClust Execution

Computes an approximate peak RAM requirement (in bytes) for running full
in-memory VoroClust on `n_obs` observations and `n_dim` features,
accounting for the R extraction matrix, row-major C++ data buffer,
optional balanced k-d tree, and label/index overhead.

## Usage

``` r
estimate_voroclust_memory(n_obs, n_dim, use_data_tree = "auto")
```

## Arguments

- n_obs:

  Numeric or integer count of observations (or raster cells).

- n_dim:

  Integer number of features (or raster layers).

- use_data_tree:

  `auto` (`n_dim <= 100`), `yes` / `TRUE`, or `no` / `FALSE`.

## Value

Estimated peak memory in bytes (numeric scalar).
