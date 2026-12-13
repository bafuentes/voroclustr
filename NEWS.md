# voroclustr 0.1.0

* Initial release wrapping Sandia National Laboratories' VoroClust C++ engine via `Rcpp` with OpenMP and `std::thread` parallelism.
* Added `terra` `SpatRaster` and `SpatVector` interfaces with categorical Raster Attribute Tables, NA inheritance, and 1-based cluster IDs (`0` for noise).
* Added out-of-core sampled fitting, block-streamed `predict()`, `estimate_radius()`, robust `"iqr"` and `"mad"` scaling, and native `.bin` persistence.
