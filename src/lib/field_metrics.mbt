// Mesh field metrics, smoothing, and release-oriented spatial diagnostics.

///|
/// Returns the total score per mesh cell.
pub fn mesh_mean_score(mesh : Mesh3D) -> Double {
  safe_ratio(mesh.total_score(), mesh.cell_count().to_double())
}

///|
/// Returns the variance of scores over all mesh cells.
pub fn mesh_score_variance(mesh : Mesh3D) -> Double {
  array_variance(mesh.scores, mesh_mean_score(mesh))
}

///|
/// Returns the coefficient of variation of a mesh field.
pub fn mesh_score_cv(mesh : Mesh3D) -> Double {
  safe_ratio(mesh_score_variance(mesh).sqrt(), mesh_mean_score(mesh).abs())
}

///|
/// Returns the number of voxels above a score threshold.
pub fn mesh_count_above(mesh : Mesh3D, threshold : Double) -> Int {
  let mut count = 0
  let mut i = 0
  while i < mesh.scores.length() {
    if mesh.scores[i] >= threshold {
      count = count + 1
    }
    i = i + 1
  }
  count
}

///|
/// Returns the fraction of active voxels above a threshold.
pub fn mesh_fraction_above(mesh : Mesh3D, threshold : Double) -> Double {
  safe_ratio(
    mesh_count_above(mesh, threshold).to_double(),
    mesh.cell_count().to_double(),
  )
}

///|
/// Returns a histogram of mesh scores.
pub fn mesh_score_histogram(mesh : Mesh3D, bins : Int) -> Histogram {
  let minimum = array_minimum(mesh.scores)
  let maximum = array_maximum(mesh.scores)
  let histogram = Histogram::new(minimum, maximum.max(minimum + 1.0e-12), bins)
  let mut i = 0
  while i < mesh.scores.length() {
    histogram.add(mesh.scores[i])
    i = i + 1
  }
  histogram
}

///|
/// Applies a scalar correction to a mesh field in place.
pub fn scale_mesh_field(mesh : Mesh3D, factor : Double) -> Unit {
  let mut i = 0
  while i < mesh.scores.length() {
    mesh.scores[i] = mesh.scores[i] * factor
    i = i + 1
  }
}

///|
/// Adds one compatible mesh field to another.
pub fn add_mesh_field(
  destination : Mesh3D,
  source : Mesh3D,
  factor : Double,
) -> Unit {
  let count = destination.scores.length().min(source.scores.length())
  let mut i = 0
  while i < count {
    destination.scores[i] = destination.scores[i] + source.scores[i] * factor
    i = i + 1
  }
}

///|
/// Returns a copy of a mesh field with a positive floor.
pub fn mesh_floor(mesh : Mesh3D, floor : Double) -> Mesh3D {
  { ..mesh, scores: mesh.scores.map(score => score.max(floor)) }
}

///|
/// Returns a copy of a mesh field clipped to an upper bound.
pub fn mesh_ceiling(mesh : Mesh3D, ceiling : Double) -> Mesh3D {
  { ..mesh, scores: mesh.scores.map(score => score.min(ceiling)) }
}

///|
/// Extracts a one-dimensional profile along the x axis.
pub fn mesh_x_profile(mesh : Mesh3D) -> Array[(Double, Double)] {
  let values = mesh_projection(mesh, "x")
  let size = mesh.cell_size().x
  let result = []
  let mut i = 0
  while i < values.length() {
    result.push((mesh.minimum.x + (i.to_double() + 0.5) * size, values[i]))
    i = i + 1
  }
  result
}

///|
/// Extracts a one-dimensional profile along the y axis.
pub fn mesh_y_profile(mesh : Mesh3D) -> Array[(Double, Double)] {
  let values = mesh_projection(mesh, "y")
  let size = mesh.cell_size().y
  let result = []
  let mut i = 0
  while i < values.length() {
    result.push((mesh.minimum.y + (i.to_double() + 0.5) * size, values[i]))
    i = i + 1
  }
  result
}

///|
/// Computes a profile normalized to its maximum.
pub fn normalize_profile(
  profile : Array[(Double, Double)],
) -> Array[(Double, Double)] {
  let maximum = array_maximum(profile.map(item => item.1)).max(1.0e-30)
  profile.map(item => (item.0, item.1 / maximum))
}

///|
/// Returns the weighted centroid of a depth profile.
pub fn profile_centroid(profile : Array[(Double, Double)]) -> Double {
  let mut weighted = 0.0
  let mut total = 0.0
  let mut i = 0
  while i < profile.length() {
    weighted = weighted + profile[i].0 * profile[i].1.max(0.0)
    total = total + profile[i].1.max(0.0)
    i = i + 1
  }
  safe_ratio(weighted, total)
}

///|
/// Computes the full width above a fraction of the profile maximum.
pub fn profile_width_above(
  profile : Array[(Double, Double)],
  fraction : Double,
) -> Double {
  if profile.length() == 0 {
    return 0.0
  }
  let maximum = array_maximum(profile.map(item => item.1))
  let threshold = maximum * clamp_probability(fraction)
  let selected = profile.filter(item => item.1 >= threshold)
  if selected.length() < 2 {
    0.0
  } else {
    selected[selected.length() - 1].0 - selected[0].0
  }
}

///|
/// Returns a dose-volume histogram from a mesh field.
pub fn dose_volume_histogram(
  mesh : Mesh3D,
  bins : Int,
) -> Array[(Double, Double)] {
  let histogram = mesh_score_histogram(mesh, bins)
  let total = mesh.cell_count().to_double().max(1.0)
  let result = []
  let mut cumulative = 0
  let mut i = histogram.counts.length()
  while i > 0 {
    i = i - 1
    cumulative = cumulative + histogram.counts[i]
    let dose = histogram.lower + (i.to_double() + 0.5) * histogram.bin_width
    result.push((dose, cumulative.to_double() / total))
  }
  result
}

///|
/// Returns a compact mesh QA summary.
pub fn mesh_metrics_summary(mesh : Mesh3D) -> String {
  "cells=" +
  mesh.cell_count().to_string() +
  ",mean=" +
  mesh_mean_score(mesh).to_string() +
  ",variance=" +
  mesh_score_variance(mesh).to_string() +
  ",cv=" +
  mesh_score_cv(mesh).to_string() +
  ",maximum=" +
  mesh.maximum().score.to_string()
}
