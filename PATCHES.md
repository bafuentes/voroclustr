# Upstream VoroClust C++ Hardening Ledger

All vendored files in `src/voroclust/` derive from Sandia National
Laboratories’ VoroClust (`src/Clustering/`, BSD-2-Clause). Excluded
upstream files: `ClusteringOptionParser.h` (CLI parser) and
`tests/BasicIO.cpp` (GTest unit test).

## Summary of Modifications

1.  **Build & CRAN Compliance (`Config.h`, `ClusteringCommon.h`, all
    `.h`/`.cpp`)**
    - Replaced CMake-generated `Config.h` with compiler-macro detection
      (`_OPENMP` -\> `USE_OPEN_MP`).
    - Removed `<iostream>`, `std::cout`, `std::cerr`, and `exit()`
      calls; routed diagnostics and warnings through main-thread-only
      `voroclust_rt::{log, warn, check_interrupt}` hooks.
    - Stripped UTF-8 BOMs, MSVC `#pragma region` directives, unused
      variables, and ODR-violating header template instantiations in
      `Utils.h`.
    - Replaced `#define PI` with `voroclust_const::pi` to prevent
      collisions with R headers.
2.  **Memory Safety & Ownership (`SphereGraph`, `ClusteringSmartTree`,
    `VoronoiClustering`, `Utils`)**
    - Fixed leaked `sorted_clusters` allocations in both
      `SphereGraph::set_active_clusters()` overloads.
    - Replaced raw `_cluster_points`, `_active_clusters`, and
      `node_front` buffers in `SphereGraph` with `std::vector` to
      prevent leaks across repeated `cluster_propagation()` invocations.
    - Deleted copy constructors/assignment operators on `SphereGraph`,
      `ClusteringSmartTree`, `VoronoiClustering`, and `ThreadPool`;
      changed `get_sphere_graph()` to return `const SphereGraph&`.
    - Fixed out-of-bounds read in `SphereGraph::add_node()` by checking
      capacity before indexing.
    - Fixed `delete[]` leak in `utils::write_binary_from_csv()` and
      partial-read cleanup in `Utils.cpp`.
    - Zero-initialized `Sphere` struct fields and fixed `add_points()`
      zero-capacity infinite loop.
3.  **64-Bit Indexing & Edge-Case Guards (`ClusteringSmartTree`,
    `SphereGraph`, `VoronoiClustering`)**
    - Promoted data/sphere indices and `active_pool` from 32-bit `int`
      to `size_t` / `std::ptrdiff_t`.
    - Guarded `ClusteringSmartTree::build_balanced_kd_tree()` against
      `_num_points == 0` underflow.
    - Guarded `SphereGraph::cluster_propagation()` against zero-count
      spheres and reset `VISITED`, `ENABLED`, and `CLUSTER_ID` on every
      invocation for idempotent re-propagation.
    - Fixed `VoronoiClustering::label_remaining()` segfault when zero
      enabled spheres exist.
4.  **Concurrency & Performance (`ThreadPool`, `ClusteringSmartTree`,
    `VoronoiClustering`)**
    - Replaced busy-wait `while (pool.busy()) {}` spinloop with
      condition-variable `ThreadPool::wait_idle()` and worker exception
      propagation.
    - Replaced `bool* batch_validity` with `std::vector<uint8_t>` to
      guarantee race-free parallel writes.
    - Inverted $`D > 100`$ interior-point counting to parallelize over
      spheres, eliminating `#pragma omp critical`.
    - Parallelized sphere-graph neighbor discovery deterministically via
      per-sphere upper-triangle buffers.
    - Made direct sphere-interior labeling deterministic and
      data-race-free; kept Voronoi labeling parallel.
    - Improved `ClusteringSmartTree::kd_tree_get_closest_seed()` to
      visit the nearer branch first using squared distances and a single
      `std::sqrt()` on return.
    - Replaced `clock()` in `ClusteringTimer` with monotonic
      `std::chrono::steady_clock`.
5.  **New Capabilities (`VoronoiClustering`)**
    - Added configurable k-d tree mode (`Auto`, `Disabled`, `Enabled`)
      and `verbose` flag.
    - Exposed `build_sphere_cover()` and `repropagate()` for decoupled
      hyperparameter sweeps.
    - Retained the enabled-sphere Voronoi k-d tree and added
      OpenMP-parallel `predict_chunk()` for out-of-core
      [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
      block classification.
