# Clustering high-dimensional remote sensing imagery with voroclustr

`voroclustr` provides a `terra`-based R interface to Sandia National
Laboratories’ VoroClust C++ algorithm for clustering of high-dimensional
remote sensing imagery (Winovich et al., 2026). VoroClust covers the
feature space with data-centered spheres of radius `radius`, builds a
connectivity graph of overlapping spheres, identifies density-peak
clusters, and resolves border regions via a Voronoi k-d tree. Because
sphere cover construction depends only on `radius` and `seed`,
downstream density-peak parameters (`detail_ceiling`, `descent_limit`,
`max_clusters`, `noise_threshold`) can be tuned rapidly without
rebuilding the cover.

**NOTE:** `voroclustr` is **NOT** an official software release by Sandia
National Laboratories. The goal of `voroclustr` is just to provide a
convenient wrapper of `VoroClust` to the `R` geospatial community. All
credit goes to the developers of `VoroClust`. The journal article
introducing `VoroClust` can be found
[here](https://ieeexplore.ieee.org/abstract/document/11489482) (Winovich
et al., 2026).

## Test data

The EnMAP level 2A (L2A) represents optical *hyperspectral* surface
reflectance imagery (**224** bands) from the German Environmental
Mapping and Analysis Program (EnMAP) satellite. The hyper-dimensionality
of such a remote sensing product represents a good opportunity to
showcase `voroclustr`.

The EnMAP L2A image corresponds to a small area within the burned area
footprint of the Mosquito fire, which was the largest fire event in the
year 2022 for California. The idea here is to see if `voroclustr` is
able to discriminate between areas with full tree mortality and areas
where the fire didn’t kill much of the vegetation. **Note:** five bands
have been excluded from the EnMAP subset for Mosquito due to their
complete lack of valid (non-NA) cells.

``` r

library(terra)
library(voroclustr)

# Import EnMAP subset for Mosquito
r <- rast(system.file("extdata", "mosquito.tif", package = "voroclustr"))

# Plot something like R-G-B
plotRGB(abs(r[[c(48, 29, 12)]]), scale = 2500)
```

![](remote_sensing_clustering_files/figure-html/unnamed-chunk-1-1.png)

## Selecting a Starting Sphere Radius

Because VoroClust uses Euclidean balls, multi-band stacks with
heterogeneous units should be scaled (`zscore` or `minmax`).
[`estimate_radius()`](https://bafuentes.github.io/voroclustr/reference/estimate_radius.md)
computes empirical $`k`$-nearest-neighbor distance quantiles on a
subsample to suggest a practical radius range:

``` r

rad_est <- estimate_radius(
  r,
  k = 9,
  sample_size = 3000L,
  scale = "minmax",
  seed = 333
)
rad_est
#> <voroclust_radius_estimate>
#>   Sample       : 3000 observations x 219 dimensions (scaling: minmax)
#>   Neighbor k   : 9
#>   Candidate radii:
#>     fine     (k-NN 50%) : 0.33946
#>     moderate (k-NN 75%) : 0.41237
#>     coarse   (k-NN 90%) : 0.5459
#>   Pairwise distance quantiles:
#>     1%     5%    10%    25%    50% 
#> 0.4557 0.7811 1.0490 1.6660 2.5790
plot(rad_est)
```

![](remote_sensing_clustering_files/figure-html/unnamed-chunk-2-1.png)

## Modular Cover Building & Rapid Hyperparameter Tuning

Build the sphere cover once with
[`voroclust_cover()`](https://bafuentes.github.io/voroclustr/reference/voroclust_cover.md),
then evaluate multiple `detail_ceiling`, `descent_limit`,
`max_clusters`, or `noise_threshold` settings instantaneously with
[`voroclust_propagate()`](https://bafuentes.github.io/voroclustr/reference/voroclust_propagate.md)
and
[`voroclust_label()`](https://bafuentes.github.io/voroclustr/reference/voroclust_label.md).
By default, active clusters are numbered `1..$K$` (ordered by descending
size), noise pixels are labeled `0L`, and input `NAs` are inherited as
`NA`.

``` r

# Calculate sphere cover
cov <- voroclust_cover(
  r,
  radius = rad_est$candidates["coarse"],
  scale = "minmax",
  seed = 333,
  threads = 1L
)
cov
#> <voroclust_cover>
#>   Spatial      : SpatRaster (109 x 134, 219 layers; full scene)
#>   Observations : 14606 (14606 valid, 0 NA/non-finite)
#>   Dimensions   : 219 (scaling: minmax)
#>   Spheres      : 559 (radius = 0.545903)
#>   C++ pointer  : active

# Propagate clusters from spheres
cov_clust <- voroclust_propagate(
  cov,
  detail_ceiling = 0.70,
  descent_limit = 0.025,
  noise_threshold = 0.01
)
summary(cov_clust)
#> VoroClust Model Summary
#> -----------------------
#> Spatial      : SpatRaster (109 x 134, 219 layers; full scene)
#> Observations : 14606 total (14606 valid, 0 NA)
#> Features     : 219 (scaling: minmax)
#> Spheres      : 559 total (349 Voronoi centers)
#> Clusters     : 2 active / 21 raw (noise label = 0, zero_based = FALSE)
#> 
#> Label distribution:
#> 
#>    0    1    2 
#>  190 7540 6876

# Materialize as a categorical SpatRaster with raster attribute table
r_clusters <- as_spatraster(cov_clust, layer_name = "Clusters")

# Plot R-G-B and clustering solution
par(mfrow = c(1, 2))
plotRGB(abs(r[[c(48, 29, 12)]]), scale = 2500)
plot(r_clusters, mar = 0, axes = FALSE)
```

![](remote_sensing_clustering_files/figure-html/unnamed-chunk-3-1.png)

``` r


# # Cluster 1 seems to match the burned area footprint
r_fire <- sieve(r_clusters, threshold = 90, directions = 4)
r_fire <- subst(r_fire, from = "Cluster 1", to = 1L, others = NA)
par(mfrow = c(1, 1))
plotRGB(abs(r[[c(48, 29, 12)]]), scale = 2500)
polys(as.polygons(r_fire), lwd = 3)
```

![](remote_sensing_clustering_files/figure-html/unnamed-chunk-3-2.png)

Sphere centers can also be inspected spatially as a
[`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html):

``` r

# Extract sphere centers
sv_spheres <- as_spatvector(cov_clust, only_enabled = TRUE, only_active = TRUE)
head(as.data.frame(sv_spheres))
#>   sphere_id data_index count enabled active cluster_id  cell
#> 1         1      13678   569    TRUE   TRUE          2 13678
#> 2         2       3797   486    TRUE   TRUE          1  3797
#> 3         3       5784   473    TRUE   TRUE          1  5784
#> 4         4      11296   469    TRUE   TRUE          1 11296
#> 5         5       8630   460    TRUE   TRUE          1  8630
#> 6         6        835   459    TRUE   TRUE          2   835

# Plot sphere centers
plotRGB(abs(r[[c(48, 29, 12)]]), scale = 2500)
polys(as.polygons(r_fire), lwd = 3)
points(sv_spheres, pch = 3, col = "white", lwd = 0.75, cex = 0.5)
```

![](remote_sensing_clustering_files/figure-html/unnamed-chunk-4-1.png)

## Out-of-Core Workflow for Large Rasters

For regional mosaics or hyperspectral scenes that exceed available RAM,
pass `sample` to
[`voroclust()`](https://bafuentes.github.io/voroclustr/reference/voroclust.md)
(or
[`voroclust_cover()`](https://bafuentes.github.io/voroclustr/reference/voroclust_cover.md)).
Scaling statistics for `zscore` and `minmax` are computed out-of-core
via
[`terra::global()`](https://rspatial.github.io/terra/reference/global.html)
and
[`terra::minmax()`](https://rspatial.github.io/terra/reference/minmax.html),
respectively. VoroClust fits on the scaled sample, and
[`predict()`](https://rspatial.github.io/terra/reference/predict.html)
streams the full scene block-by-block through the OpenMP Voronoi k-d
tree directly to disk. Enabling `return_distance = TRUE` adds a second
layer measuring Euclidean distance to the nearest enabled sphere center,
which is useful for flagging out-of-distribution pixels (i.e., outliers)
via `max_dist`. Note that scaling statistics for `iqr` and `mad` are
computed from in-memory values, so these robust alternatives are not
currently available for out-of-core processing.

``` r

out_tif <- tempfile(fileext = ".tif")

ooc <- voroclust(
  r,
  radius = rad_est$candidates["coarse"],
  scale = "minmax",
  scale_scope = "global",
  sample = 1000,
  sample_method = "regular",
  detail_ceiling = 0.70,
  descent_limit = 0.025,
  noise_threshold = 0.01,
  max_dist = 3,
  return_distance = TRUE,
  seed = 333,
  threads = 1L,
  chunk_rows = 216,
  filename = out_tif,
  overwrite = TRUE,
  return_model = TRUE,
  use_data_tree = TRUE
)

ooc$clusters
#> class       : SpatRaster
#> size        : 109, 134, 2  (nrow, ncol, nlyr)
#> resolution  : 30, 30  (x, y)
#> extent      : 697125, 701145, 4328355, 4331625  (xmin, xmax, ymin, ymax)
#> coord. ref. : WGS 84 / UTM zone 10N (EPSG:32610)
#> source      : file2347730bebd8.tif
#> names       :   cluster, voronoi_dist
#> min values  :     Noise,            0
#> max values  : Cluster 2,     2.359675
plot(ooc$clusters, mar = c(2,2,2,6))
```

![](remote_sensing_clustering_files/figure-html/unnamed-chunk-5-1.png)

## Persistence Across R Sessions

Fitted voroclust_model objects serialize cleanly with standard
[`saveRDS()`](https://rspatial.github.io/terra/reference/serialize.html)
or
[`readRDS()`](https://rspatial.github.io/terra/reference/serialize.html)
(rebuilding their lightweight Voronoi k-d tree transparently on the next
[`predict()`](https://rspatial.github.io/terra/reference/predict.html)
call), while
[`save_voroclust_bin()`](https://bafuentes.github.io/voroclustr/reference/save_voroclust_bin.md)
or
[`load_voroclust_bin()`](https://bafuentes.github.io/voroclustr/reference/load_voroclust_bin.md)
persist the full sphere cover in VoroClust’s native `.bin` format for
cross-session parameter sweeps.

``` r

rds_path <- tempfile(fileext = ".rds")
saveRDS(ooc$model, rds_path)
mod_reloaded <- readRDS(rds_path)

r_pred <- predict(mod_reloaded, r, threads = 1L)
all.equal(
  as.integer(values(r_pred, mat = FALSE)),
  as.integer(values(ooc$clusters[[1L]], mat = FALSE))
)
#> [1] TRUE

unlink(c(out_tif, paste0(out_tif, ".aux.xml"), rds_path))
```

## References

N. Winovich et al., “VoroClust: Scalable Clustering for Remote Sensing,”
in IEEE Journal of Selected Topics in Applied Earth Observations and
Remote Sensing, vol. 19, pp. 15071-15089, 2026, doi:
10.1109/JSTARS.2026.3686609.
