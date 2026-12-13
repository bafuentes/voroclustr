# Re-Apply Cluster Filtering or Noise Thresholding (Stage 5 Only)

Re-labels an existing `voroclust_model` with updated `max_clusters` or
`noise_threshold` without recomputing the sphere cover or graph
propagation.

## Usage

``` r
voroclust_label(
  object,
  max_clusters = NULL,
  noise_threshold = NULL,
  zero_based = object$zero_based
)
```

## Arguments

- object:

  A voroclust_model object with an active session cover pointer.

- max_clusters:

  Optional positive integer capping active clusters. Mutually exclusive
  with `noise_threshold`.

- noise_threshold:

  Optional numeric in `[0, 1]` noise fraction. Mutually exclusive with
  `max_clusters`.

- zero_based:

  Logical; if `FALSE` (default), returns 1-based contiguous cluster IDs
  (`1..K`) with `0L` for noise.

## Value

A new voroclust_model S3 object.
