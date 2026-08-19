// Additional field metrics used by spatial review tools.

///|
/// Returns the mesh score sum.
pub fn field_score_sum(mesh : Mesh3D) -> Double {
  mesh.total_score()
}

///|
/// Returns the mesh cell count.
pub fn field_cell_count(mesh : Mesh3D) -> Int {
  mesh.cell_count()
}

///|
/// Returns the mesh maximum score.
pub fn field_score_maximum(mesh : Mesh3D) -> Double {
  mesh.maximum().score
}

///|
/// Returns the mesh mean score.
pub fn field_score_mean(mesh : Mesh3D) -> Double {
  mesh_mean_score(mesh)
}

///|
/// Returns the mesh score variance.
pub fn field_score_spread(mesh : Mesh3D) -> Double {
  mesh_score_variance(mesh)
}

///|
/// Returns the mesh score IQR.
pub fn field_score_iqr(mesh : Mesh3D) -> Double {
  mesh_score_iqr(mesh)
}

///|
/// Returns the mesh volume.
pub fn field_volume(mesh : Mesh3D) -> Double {
  box_volume(Box3D::new(mesh.minimum, mesh.maximum))
}

///|
/// Returns the mesh integral.
pub fn field_integral(mesh : Mesh3D) -> Double {
  mesh_volume_integral(mesh)
}

///|
/// Returns the mesh average.
pub fn field_average(mesh : Mesh3D) -> Double {
  mesh_volume_average(mesh)
}

///|
/// Returns the mesh uniformity.
pub fn field_uniformity(mesh : Mesh3D) -> Double {
  mesh_uniformity(mesh)
}

///|
/// Returns the field threshold fraction.
pub fn field_threshold_fraction(mesh : Mesh3D, threshold : Double) -> Double {
  mesh_fraction_above(mesh, threshold)
}

///|
/// Returns the field hotspot score.
pub fn field_hotspot_score(mesh : Mesh3D, threshold : Double) -> Double {
  hotspot_score(mesh, threshold)
}

///|
/// Returns the field top-decile score fraction.
pub fn field_top_decile(mesh : Mesh3D) -> Double {
  mesh_top_score_fraction(mesh, 0.1)
}

///|
/// Returns the field edge-center ratio.
pub fn field_edge_center_ratio(mesh : Mesh3D) -> Double {
  mesh_edge_center_ratio(mesh)
}

///|
/// Returns the field metric line.
pub fn field_metric_line(mesh : Mesh3D) -> String {
  "cells=" +
  field_cell_count(mesh).to_string() +
  ",maximum=" +
  field_score_maximum(mesh).to_string() +
  ",mean=" +
  field_score_mean(mesh).to_string()
}
