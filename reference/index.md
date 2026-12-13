# Package index

## Core Clustering & Modular Tuning

End-to-end clustering and decoupled sphere-cover / propagation stages.

- [`voroclust()`](https://bafuentes.github.io/voroclustr/reference/voroclust.md)
  : Scalable Density-Based Clustering with VoroClust
- [`voroclust_cover()`](https://bafuentes.github.io/voroclustr/reference/voroclust_cover.md)
  : Build a VoroClust Sphere Cover and Connectivity Graph (Stages 1-3)
- [`voroclust_propagate()`](https://bafuentes.github.io/voroclustr/reference/voroclust_propagate.md)
  : Propagate Density-Peak Clusters on a VoroClust Sphere Cover (Stages
  4-5)
- [`voroclust_label()`](https://bafuentes.github.io/voroclustr/reference/voroclust_label.md)
  : Re-Apply Cluster Filtering or Noise Thresholding (Stage 5 Only)

## Prediction & Spatial Materialization

Out-of-core Voronoi classification and terra spatial outputs.

- [`predict(`*`<voroclust_model>`*`)`](https://bafuentes.github.io/voroclustr/reference/predict.voroclust_model.md)
  : Predict Cluster Membership Using a Fitted VoroClust Model
- [`as_spatraster()`](https://bafuentes.github.io/voroclustr/reference/as_spatraster.md)
  : Materialize a VoroClust Model as a Categorical SpatRaster
- [`as_spatvector()`](https://bafuentes.github.io/voroclustr/reference/as_spatvector.md)
  : Extract VoroClust Sphere Centers as a Spatial Point SpatVector
- [`spheres()`](https://bafuentes.github.io/voroclustr/reference/spheres.md)
  : Extract Sphere Cover Metadata

## Diagnostics, Memory & Binary Persistence

Radius estimation, memory guards, and cross-session binary I/O.

- [`estimate_radius()`](https://bafuentes.github.io/voroclustr/reference/estimate_radius.md)
  : Estimate Candidate Sphere Radii for VoroClust
- [`plot(`*`<voroclust_radius_estimate>`*`)`](https://bafuentes.github.io/voroclustr/reference/plot.voroclust_radius_estimate.md)
  : Plot Sorted k-Nearest-Neighbor Distance Curve for Radius Selection
- [`estimate_voroclust_memory()`](https://bafuentes.github.io/voroclustr/reference/estimate_voroclust_memory.md)
  : Estimate Peak Memory Footprint for In-Memory VoroClust Execution
- [`save_voroclust_bin()`](https://bafuentes.github.io/voroclustr/reference/save_voroclust_bin.md)
  : Save a VoroClust Sphere Cover (and Optional k-d Tree) to Binary
  Files
- [`load_voroclust_bin()`](https://bafuentes.github.io/voroclustr/reference/load_voroclust_bin.md)
  : Reload a Saved VoroClust Binary Sphere Cover
- [`voroclust_build_info()`](https://bafuentes.github.io/voroclustr/reference/voroclust_build_info.md)
  : Inspect voroclustr C++ Build Configuration
