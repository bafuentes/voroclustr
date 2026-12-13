# voroclustr
Provides an `Rcpp` interface to the [`VoroClust`](https://github.com/sandialabs/VoroClust) scalable, density-based clustering algorithm ([Winovich et al., 2026](https://ieeexplore.ieee.org/document/11489482)) with [`terra`](https://github.com/rspatial/terra) geospatial integration for high-dimensional remote sensing rasters, point clouds, and tabular datasets. Uses maximal sphere covers, density-peak graph propagation, and Voronoi k-d tree partitioning for in-memory and out-of-core clustering workflows.

**NOTE:** `voroclustr` is **NOT** an official software release by Sandia National Laboratories. The goal of `voroclustr` is just to provide a convenient wrapper of the [`VoroClust`](https://github.com/sandialabs/VoroClust) software to the `R` geospatial community. The journal article introducing `VoroClust` can be found [here](https://ieeexplore.ieee.org/abstract/document/11489482) (Winovich et al., 2026).

## Installation

You can install the development version of `voroclustr` as follows:
``` r
remotes::install_github(https://github.com/bafuentes/voroclustr)
```

## Current state, use of generative AI, and next steps

`voroclustr` is currently in experimental mode, but all its functions have been tested and a short vignette showcasing its use for real-world applications is available. `voroclustr` was born as a lazy Sunday mini-project to test the coding capabilities of Gemini 4 Neon. The AI agent did a pretty decent job with relatively low human input. However, one must remember that these tasks are very easy for the agent when it builds from mature, grade-A software such as [`VoroClust`](https://github.com/sandialabs/VoroClust), [`Rcpp`](https://github.com/rcppcore/rcpp) and [`terra`](https://github.com/rspatial/terra). All credit goes to the creators and contributors of these remarkable projects.

Next step for `voroclustr` is to put more real human effort toward a production-ready R package hosted by `CRAN`.


