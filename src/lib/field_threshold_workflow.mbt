// Field threshold workflows for hotspot, occupancy, and intervention review.

///|
/// Returns voxel indices whose score is above a threshold.
pub fn hotspot_indices(mesh : Mesh3D, threshold : Double) -> Array[VoxelIndex] {
  mesh.nonzero_values(threshold).map(value => value.index)
}

///|
/// Returns the physical centers of hotspot voxels.
pub fn hotspot_centers(mesh : Mesh3D, threshold : Double) -> Array[Vector3] {
  mesh.nonzero_values(threshold).map(value => value.center)
}

///|
/// Computes the total score contained in hotspot voxels.
pub fn hotspot_score(mesh : Mesh3D, threshold : Double) -> Double {
  mesh
  .nonzero_values(threshold)
  .fold(init=0.0, (total, value) => total + value.score)
}

///|
/// Computes the volume fraction above a threshold.
pub fn hotspot_volume_fraction(mesh : Mesh3D, threshold : Double) -> Double {
  mesh_fraction_above(mesh, threshold)
}

///|
/// Returns a quality gate for hotspot occupancy.
pub fn hotspot_occupancy_gate(
  mesh : Mesh3D,
  threshold : Double,
  maximum_fraction : Double,
) -> QualityGate {
  let observed = hotspot_volume_fraction(mesh, threshold)
  metric_limit_gate(
    "hotspot-occupancy",
    observed,
    maximum_fraction.max(0.0),
    AuditSeverity::Warning,
  )
}

///|
/// Computes a threshold needed to capture a requested score fraction.
pub fn threshold_for_score_fraction(
  mesh : Mesh3D,
  requested_fraction : Double,
) -> Double {
  let sorted = mesh.scores.copy()
  let target = clamp_probability(requested_fraction)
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
  let mut total = 0.0
  let target_score = mesh.total_score() * target
  i = 0
  while i < sorted.length() {
    total = total + sorted[i]
    if total >= target_score {
      return sorted[i]
    }
    i = i + 1
  }
  0.0
}

///|
/// Computes the dose-volume index at a requested threshold.
pub fn dose_volume_index(mesh : Mesh3D, threshold : Double) -> Double {
  let volume = mesh_volume_integral(mesh)
  let hotspot = hotspot_score(mesh, threshold) *
    mesh.cell_size().x *
    mesh.cell_size().y *
    mesh.cell_size().z
  safe_ratio(hotspot, volume)
}

///|
/// Returns a depth profile threshold crossing.
pub fn depth_threshold_crossing(mesh : Mesh3D, threshold : Double) -> Double? {
  let profile = mesh_depth_profile(mesh, 1)
  let mut i = 0
  while i < profile.length() {
    if profile[i].1 >= threshold {
      return Some(profile[i].0)
    }
    i = i + 1
  }
  None
}

///|
/// Builds a field review report.
pub fn field_review_report(
  mesh : Mesh3D,
  threshold : Double,
  maximum_fraction : Double,
) -> QualityReport {
  let gate = hotspot_occupancy_gate(mesh, threshold, maximum_fraction)
  {
    gates: [gate],
    passed: gate.passed,
    errors: 0,
    warnings: if gate.passed {
      0
    } else {
      1
    },
    release_ready: gate.passed,
  }
}

///|
/// Produces a compact hotspot review summary.
pub fn field_threshold_summary(mesh : Mesh3D, threshold : Double) -> String {
  "threshold=" +
  threshold.to_string() +
  ",hotspot_score=" +
  hotspot_score(mesh, threshold).to_string() +
  ",volume_fraction=" +
  hotspot_volume_fraction(mesh, threshold).to_string() +
  ",maximum=" +
  mesh.maximum().score.to_string()
}
