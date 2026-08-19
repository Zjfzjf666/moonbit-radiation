// Higher-order field interpolation and spatial comparison utilities.

///|
/// Returns a trilinearly interpolated mesh score at a world point.
pub fn mesh_interpolated_score(mesh : Mesh3D, point : Vector3) -> Double {
  mesh.trilinear(point)
}

///|
/// Returns a linearly interpolated field along a segment.
pub fn sample_mesh_segment(
  mesh : Mesh3D,
  start : Vector3,
  end : Vector3,
  samples : Int,
) -> Array[(Double, Double)] {
  let count = samples.max(2)
  let result = []
  let mut i = 0
  while i < count {
    let fraction = i.to_double() / (count - 1).to_double()
    let point = start.lerp(end, fraction)
    result.push((fraction, mesh_interpolated_score(mesh, point)))
    i = i + 1
  }
  result
}

///|
/// Integrates a mesh field along a segment.
pub fn integrate_mesh_segment(
  mesh : Mesh3D,
  start : Vector3,
  end : Vector3,
  samples : Int,
) -> Double {
  let profile = sample_mesh_segment(mesh, start, end, samples)
  integrate_trapezoid(profile) * start.distance(end)
}

///|
/// Computes the peak mesh score along a segment.
pub fn maximum_mesh_segment(
  mesh : Mesh3D,
  start : Vector3,
  end : Vector3,
  samples : Int,
) -> Double {
  array_maximum(
    sample_mesh_segment(mesh, start, end, samples).map(point => point.1),
  )
}

///|
/// Computes an average mesh score along a segment.
pub fn mean_mesh_segment(
  mesh : Mesh3D,
  start : Vector3,
  end : Vector3,
  samples : Int,
) -> Double {
  array_mean(
    sample_mesh_segment(mesh, start, end, samples).map(point => point.1),
  )
}

///|
/// Compares two compatible mesh fields using an RMS difference.
pub fn mesh_rms_difference(first : Mesh3D, second : Mesh3D) -> Double {
  let count = first.scores.length().min(second.scores.length())
  if count == 0 {
    return 0.0
  }
  let mut total = 0.0
  let mut i = 0
  while i < count {
    let difference = first.scores[i] - second.scores[i]
    total = total + difference * difference
    i = i + 1
  }
  (total / count.to_double()).sqrt()
}

///|
/// Computes a normalized mesh correlation coefficient.
pub fn mesh_correlation(first : Mesh3D, second : Mesh3D) -> Double {
  correlation(first.scores, second.scores)
}

///|
/// Returns a mesh difference field.
pub fn subtract_mesh_field(first : Mesh3D, second : Mesh3D) -> Mesh3D {
  let count = first.scores.length().min(second.scores.length())
  let scores = first.scores.copy()
  let mut i = 0
  while i < count {
    scores[i] = scores[i] - second.scores[i]
    i = i + 1
  }
  { ..first, scores, }
}

///|
/// Returns a mesh ratio field with a stable zero denominator.
pub fn ratio_mesh_field(numerator : Mesh3D, denominator : Mesh3D) -> Mesh3D {
  let count = numerator.scores.length().min(denominator.scores.length())
  let scores = numerator.scores.copy()
  let mut i = 0
  while i < count {
    scores[i] = safe_ratio(numerator.scores[i], denominator.scores[i])
    i = i + 1
  }
  { ..numerator, scores, }
}

///|
/// Returns a spatial gate for a field maximum.
pub fn mesh_maximum_gate(
  mesh : Mesh3D,
  maximum_allowed : Double,
) -> QualityGate {
  let observed = mesh.maximum().score
  let passed = observed <= maximum_allowed
  make_quality_gate(
    "field-maximum",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "observed=" + observed.to_string(),
  )
}

///|
/// Computes a field integral weighted by voxel volume.
pub fn mesh_volume_integral(mesh : Mesh3D) -> Double {
  let size = mesh.cell_size()
  mesh.total_score() * size.x.abs() * size.y.abs() * size.z.abs()
}

///|
/// Computes a field average weighted by voxel volume.
pub fn mesh_volume_average(mesh : Mesh3D) -> Double {
  safe_ratio(
    mesh_volume_integral(mesh),
    box_volume(Box3D::new(mesh.minimum, mesh.maximum)),
  )
}

///|
/// Produces a spatial comparison summary.
pub fn mesh_comparison_summary(first : Mesh3D, second : Mesh3D) -> String {
  "rms_difference=" +
  mesh_rms_difference(first, second).to_string() +
  ",correlation=" +
  mesh_correlation(first, second).to_string() +
  ",volume_average_first=" +
  mesh_volume_average(first).to_string() +
  ",volume_average_second=" +
  mesh_volume_average(second).to_string()
}
