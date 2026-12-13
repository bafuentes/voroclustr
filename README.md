# voroclustr

<!-- badges: start -->
[![R-CMD-check](https://github.com/<username>/voroclustr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/bafuentes/voroclustr/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/<username>/voroclustr/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/bafuentes/voroclustr/actions/workflows/pkgdown.yaml)
[![License: BSD-2-Clause](https://img.shields.io/badge/License-BSD_2--Clause-blue.svg)](https://opensource.org/licenses/BSD-2-Clause)
<!-- badges: end -->

`voroclustr` provides an [`Rcpp`](https://github.com/rcppcore/rcpp) interface to Sandia National Laboratories' [`VoroClust`](https://github.com/sandialabs/VoroClust) density-based clustering algorithm (Winovich et al., 2026) with [`terra`](https://github.com/rspatial/terra) geospatial integration for multi-band rasters, hyperspectral imagery, spatial vector attributes, and tabular matrices.

[`VoroClust`](https://github.com/sandialabs/VoroClust) models cluster geometry by constructing a data-centered maximal sphere cover of radius $r$, building an overlap connectivity graph over sphere centers, propagating clusters downward from local density peaks, and resolving boundary observations via a Voronoi k-d tree partition.

**NOTE:** `voroclustr` is **NOT** an official software release by Sandia National Laboratories. The goal of `voroclustr` is just to provide a convenient wrapper of the [`VoroClust`](https://github.com/sandialabs/VoroClust) software to the `R` geospatial community. The journal article introducing `VoroClust` can be found [here](https://ieeexplore.ieee.org/abstract/document/11489482) (Winovich et al., 2026).

## Current state, use of generative AI, and next steps

`voroclustr` is currently in experimental mode, but all its functions have been tested and a short vignette showcasing its use for real-world applications is available [here](https://bafuentes.github.io/voroclustr/articles/remote_sensing_clustering.html). `voroclustr` was born as a lazy Sunday mini-project to test the coding capabilities of Gemini 4 Neon. The AI agent did a pretty decent job with relatively low human input. However, one must remember that these tasks are very easy for the agent when it builds from mature, grade-A software such as [`VoroClust`](https://github.com/sandialabs/VoroClust), [`Rcpp`](https://github.com/rcppcore/rcpp) and [`terra`](https://github.com/rspatial/terra). All credit goes to the creators and contributors of these remarkable projects.

Next step for `voroclustr` is to put more real human effort toward a production-ready R package hosted by `CRAN`.

## Installation

Install the development version from GitHub (requires a C++17 compiler; OpenMP is enabled automatically when supported by your toolchain):

```r
# install.packages("remotes")
remotes::install_github("<username>/voroclustr")
```

Verify OpenMP support and detected threads after installation:

```r
voroclustr::voroclust_build_info()
```

## Quick Start

Quick example with tabular data
```r
library(terra)
library(voroclustr)

# Noisy moons synthetic dataset
nm <- read.csv(system.file("extdata", "noisy_moons.csv", package = "voroclustr"))

# Estimate candidate radii in scaled feature space
rad <- estimate_radius(nm, k = 150, seed = 999)
plot(rad)

# Build sphere cover once (Stages 1-3)
cov <- voroclust_cover(nm, radius = rad$candidates["moderate"])

# Tune density-peak propagation and noise filtering without rebuilding the cover (Stages 4-5)
mod <- voroclust_propagate(
  cov,
  detail_ceiling = 0.85,
  descent_limit = 0.15,
  noise_threshold = 0.05
)
summary(mod)

# Plot solution
plot(nm$x, nm$y, col = mod$labels, pch = 3)
points(
  nm$x[mod$spheres$data_index], nm$y[mod$spheres$data_index],
  pch = 21, col = "green", lw = 3, cex = 3
)

```

## Citation

If you use `voroclustr` in published work, please cite the VoroClust methodology paper and upstream software release (also available via `citation("voroclustr")`):

* Winovich, N., Moynihan, L., Abdelrahman, O., West, R. D., Dauphin, S., Tucker, J. D., Huerta, G., Potter, K., Forrest, R., Phillips, C., & Ebeida, M. (2026). VoroClust: Scalable Clustering for Remote Sensing. *IEEE Journal of Selected Topics in Applied Earth Observations and Remote Sensing*, 19. https://doi.org/10.1109/JSTARS.2026.3686609


* Fuentes B., Ebeida M. (2026). “voroclustr: R implementation of the VoroClust C++ software for scalable clustering of remote sensing data.” <https://github.com/bafuentes/voroclustr>.

## License

`voroclustr` is released under the **BSD 2-Clause License**. The vendored and C++ core under `src/voroclustr/` retains Sandia National Laboratories' original BSD-2-Clause copyright notice; see `LICENSE` and `inst/COPYRIGHTS` for details.



