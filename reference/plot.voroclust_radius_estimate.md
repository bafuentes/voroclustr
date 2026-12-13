# Plot Sorted k-Nearest-Neighbor Distance Curve for Radius Selection

Visualizes the sorted `k`-NN distances returned by
[`estimate_radius()`](https://bafuentes.github.io/voroclustr/reference/estimate_radius.md)
with horizontal reference lines marking the `fine`, `moderate`, and
`coarse` candidate sphere radii.

## Usage

``` r
# S3 method for class 'voroclust_radius_estimate'
plot(
  x,
  main = sprintf("VoroClust Radius Diagnostic (%d-NN Distance Curve)", x$k),
  xlab = "Sampled Observations (sorted by k-NN distance)",
  ylab = sprintf("%d-NN Euclidean Distance (%s scale)", x$k, x$scale),
  ...
)
```

## Arguments

- x:

  A `voroclust_radius_estimate` object.

- main:

  Plot title.

- xlab:

  X-axis label.

- ylab:

  Y-axis label.

- ...:

  Additional graphical parameters passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Invisibly returns `x`.
