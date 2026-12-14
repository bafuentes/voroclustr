# voroclustr

<!-- badges: start -->
[![R-CMD-check](https://github.com/bafuentes/voroclustr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/bafuentes/voroclustr/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/bafuentes/voroclustr/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/bafuentes/voroclustr/actions/workflows/pkgdown.yaml)
[![License: BSD-2-Clause](https://img.shields.io/badge/License-BSD_2--Clause-blue.svg)](https://opensource.org/licenses/BSD-2-Clause)
<!-- badges: end -->

<br clear="left"/>
<img src="man/figures/vorologo.png" align="right" width="330" height="300"/>
<br clear="left"/>

`voroclustr` provides an [`Rcpp`](https://github.com/rcppcore/rcpp) interface to [`VoroClust`](https://github.com/sandialabs/VoroClust) density-based clustering algorithm (Winovich et al., 2026) with [`terra`](https://github.com/rspatial/terra) geospatial integration for multi-band rasters, hyperspectral imagery, spatial vector attributes or coordinates, and tabular matrices. [`VoroClust`](https://github.com/sandialabs/VoroClust) is software from Sandia National Laboratories.

[`VoroClust`](https://github.com/sandialabs/VoroClust) models cluster geometry by constructing a data-centered maximal sphere cover of radius $r$, building an overlap connectivity graph over sphere centers, propagating clusters downward from local density peaks, and resolving boundary observations via a Voronoi k-d tree partition.

**NOTE:** `voroclustr` is **NOT** an official software release by Sandia National Laboratories. The goal of `voroclustr` is just to provide a convenient wrapper of the [`VoroClust`](https://github.com/sandialabs/VoroClust) software to the `R` geospatial community. The journal article introducing `VoroClust` can be found [here](https://ieeexplore.ieee.org/abstract/document/11489482) (Winovich et al., 2026).

## Current state, declaration of generative AI, and next steps

`voroclustr` is currently in experimental mode, but all its functions have been tested and a short vignette showcasing its use for real-world applications is available [here](https://bafuentes.github.io/voroclustr/articles/remote_sensing_clustering.html).

`voroclustr` was born as a lazy sunday mini-project to test the coding capabilities of Gemini 4 Neon. The AI agent did a pretty decent job in building the `R` interface to [`VoroClust`](https://github.com/sandialabs/VoroClust) with relatively low human input. However, one must remember that these tasks are very easy for the agent when it builds from mature, grade-A software such as [`VoroClust`](https://github.com/sandialabs/VoroClust), [`Rcpp`](https://github.com/rcppcore/rcpp) and [`terra`](https://github.com/rspatial/terra). More importantly, one must acknowledge the creators and contributors of these remarkable projects, all the credit goes to them.

Next step for `voroclustr` is to put more human effort toward a production-ready R package hosted by `CRAN`.

## Installation

Install the development version from GitHub (requires a C++17 compiler; OpenMP is enabled automatically when supported by your toolchain):

```r
# install.packages("remotes")
remotes::install_github("bafuentes/voroclustr")
```

Verify OpenMP support and detected threads after installation:

```r
voroclustr::voroclust_build_info()
```

## Quick Start

Quick example with a SpatVector representing a synthetic point cloud of a tree with noise
```r
library(terra)
library(lattice)
library(voroclustr)

# Synthetic point cloud of tree with noise around
tree_pc <- vect(
  system.file("extdata", "tree_pts.gpkg", package = "voroclustr")
)

# Estimate candidate radii in scaled feature space
sphere_radius <- estimate_radius(
  tree_pc, 
  k = 3,
  scale = "minmax",
  seed = 333
)

# Build sphere cover once
sphere_coverage <- voroclust_cover(
  tree_pc,
  radius = sphere_radius$candidates["fine"],
  scale = "minmax",
  seed = 333
)

# Tune density-peak propagation and noise filtering without rebuilding the cover
voroclust_model <- voroclust_propagate(
  sphere_coverage,
  detail_ceiling = 0.25,
  descent_limit = 0.1,
  noise_threshold = 0.1,
)

# Transfer VoroClust solution to SpatVector
tree_pc$cluster <- voroclust_model$labels

# Plot clustered point cloud
lattice::cloud(
  z ~ x * y,  data = as.data.frame(tree_pc),
  groups = cluster,
  par.settings = list(
    superpose.symbol = list(col = c("darkgrey", "darkgreen", "orange"))
  ),
  auto.key = TRUE
)
```
<p align="center">
    <img src="man/figures/tree_pc.png" width="50%">
</p>

## Citation

If you use `voroclustr` in published work, please cite the VoroClust methodology paper and software release (also available via `citation("voroclustr")`):

* Winovich, N., Moynihan, L., Abdelrahman, O., West, R. D., Dauphin, S., Tucker, J. D., Huerta, G., Potter, K., Forrest, R., Phillips, C., & Ebeida, M. (2026). VoroClust: Scalable Clustering for Remote Sensing. *IEEE Journal of Selected Topics in Applied Earth Observations and Remote Sensing*, 19. https://doi.org/10.1109/JSTARS.2026.3686609


* Fuentes B., Ebeida M. (2026). “voroclustr: R implementation of the VoroClust C++ software for scalable clustering of remote sensing data.” <https://github.com/bafuentes/voroclustr>.

## License

`voroclustr` is released under the **BSD 2-Clause License**. The vendored and C++ core under `src/voroclustr/` retains Sandia National Laboratories' original BSD-2-Clause copyright notice; see `LICENSE` and `inst/COPYRIGHTS` for details.



