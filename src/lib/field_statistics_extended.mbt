// Extended spatial statistics for mesh-based dose and fluence studies.

///|
/// Computes a weighted percentile of mesh scores.
pub fn mesh_score_percentile(mesh : Mesh3D, percentile : Double) -> Double {
  array_quantile(mesh.scores, percentile)
}

///|
/// Computes the interquartile range of mesh scores.
pub fn mesh_score_iqr(mesh : Mesh3D) -> Double {
  mesh_score_percentile(mesh, 0.75) - mesh_score_percentile(mesh, 0.25)
}

///|
/// Returns the score range of a mesh field.
pub fn mesh_score_range(mesh : Mesh3D) -> (Double, Double) {
  (array_minimum(mesh.scores), array_maximum(mesh.scores))
}

///|
/// Computes the fraction of total score in the highest scoring voxels.
pub fn mesh_top_score_fraction(mesh : Mesh3D, fraction : Double) -> Double {
  let sorted = mesh.scores.copy()
  let mut i = 0
  while i < sorted.length() {
    let mut best = i
    let mut j = i + 1
    while j < sorted.length() {
      if sorted[j] > sorted[best] {
        best = j
      }
      j = j + 1
    }
    let temporary = sorted[i]
    sorted[i] = sorted[best]
    sorted[best] = temporary
    i = i + 1
  }
  let count = (clamp_probability(fraction) * sorted.length().to_double())
    .ceil()
    .to_int()
    .min(sorted.length())
  let top_values = []
  let mut index = 0
  while index < count {
    top_values.push(sorted[index])
    index = index + 1
  }
  let top = array_sum(top_values)
  safe_ratio(top, mesh.total_score())
}

///|
/// Computes a spatial uniformity score from the coefficient of variation.
pub fn mesh_uniformity(mesh : Mesh3D) -> Double {
  1.0 / (1.0 + mesh_score_cv(mesh).abs())
}

///|
/// Creates a mesh uniformity gate.
pub fn mesh_uniformity_gate(
  mesh : Mesh3D,
  minimum_uniformity : Double,
) -> QualityGate {
  let observed = mesh_uniformity(mesh)
  make_quality_gate(
    "field-uniformity",
    observed >= minimum_uniformity,
    AuditSeverity::Warning,
    "uniformity=" + observed.to_string(),
  )
}

///|
/// Computes an edge-to-center ratio from a z profile.
pub fn mesh_edge_center_ratio(mesh : Mesh3D) -> Double {
  let profile = mesh_projection(mesh, "z")
  if profile.length() < 2 {
    0.0
  } else {
    safe_ratio(
      profile[0] + profile[profile.length() - 1],
      profile[profile.length() / 2] * 2.0,
    )
  }
}

///|
/// Produces a field statistics summary.
pub fn field_statistics_extended_summary(mesh : Mesh3D) -> String {
  let (minimum, maximum) = mesh_score_range(mesh)
  "minimum=" +
  minimum.to_string() +
  ",maximum=" +
  maximum.to_string() +
  ",iqr=" +
  mesh_score_iqr(mesh).to_string() +
  ",uniformity=" +
  mesh_uniformity(mesh).to_string() +
  ",top_fraction=" +
  mesh_top_score_fraction(mesh, 0.1).to_string()
}
