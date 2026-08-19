// Three-dimensional field post-processing and track-to-mesh scoring.

///|
/// Projects a 3D mesh onto the x, y, or z axis.
pub fn mesh_projection(mesh : Mesh3D, axis : String) -> Array[Double] {
  let size = if axis == "x" {
    mesh.cells_x
  } else if axis == "y" {
    mesh.cells_y
  } else {
    mesh.cells_z
  }
  let result = Array::make(size, 0.0)
  let mut k = 0
  while k < mesh.cells_z {
    let mut j = 0
    while j < mesh.cells_y {
      let mut i = 0
      while i < mesh.cells_x {
        let index = { i, j, k }
        let score = mesh.score_at(index)
        let target = if axis == "x" { i } else if axis == "y" { j } else { k }
        result[target] = result[target] + score
        i = i + 1
      }
      j = j + 1
    }
    k = k + 1
  }
  result
}

///|
/// Returns a two-dimensional xy slice at a clamped z index.
pub fn mesh_slice_xy(mesh : Mesh3D, k_index : Int) -> Array[Double] {
  let k = k_index.min(mesh.cells_z - 1).max(0)
  let result = Array::make(mesh.cells_x * mesh.cells_y, 0.0)
  let mut j = 0
  while j < mesh.cells_y {
    let mut i = 0
    while i < mesh.cells_x {
      result[j * mesh.cells_x + i] = mesh.score_at({ i, j, k })
      i = i + 1
    }
    j = j + 1
  }
  result
}

///|
/// Returns a two-dimensional xz slice at a clamped y index.
pub fn mesh_slice_xz(mesh : Mesh3D, j_index : Int) -> Array[Double] {
  let j = j_index.min(mesh.cells_y - 1).max(0)
  let result = Array::make(mesh.cells_x * mesh.cells_z, 0.0)
  let mut k = 0
  while k < mesh.cells_z {
    let mut i = 0
    while i < mesh.cells_x {
      result[k * mesh.cells_x + i] = mesh.score_at({ i, j, k })
      i = i + 1
    }
    k = k + 1
  }
  result
}

///|
/// Returns a two-dimensional yz slice at a clamped x index.
pub fn mesh_slice_yz(mesh : Mesh3D, i_index : Int) -> Array[Double] {
  let i = i_index.min(mesh.cells_x - 1).max(0)
  let result = Array::make(mesh.cells_y * mesh.cells_z, 0.0)
  let mut k = 0
  while k < mesh.cells_z {
    let mut j = 0
    while j < mesh.cells_y {
      result[k * mesh.cells_y + j] = mesh.score_at({ i, j, k })
      j = j + 1
    }
    k = k + 1
  }
  result
}

///|
/// Returns the central finite-difference gradient of one voxel.
pub fn mesh_gradient(mesh : Mesh3D, index : VoxelIndex) -> Vector3 {
  let center = mesh.score_at(index)
  let x_low = mesh.score_at({ i: index.i - 1, j: index.j, k: index.k })
  let x_high = mesh.score_at({ i: index.i + 1, j: index.j, k: index.k })
  let y_low = mesh.score_at({ i: index.i, j: index.j - 1, k: index.k })
  let y_high = mesh.score_at({ i: index.i, j: index.j + 1, k: index.k })
  let z_low = mesh.score_at({ i: index.i, j: index.j, k: index.k - 1 })
  let z_high = mesh.score_at({ i: index.i, j: index.j, k: index.k + 1 })
  let size = mesh.cell_size()
  Vector3::new(
    if size.x <= 0.0 {
      0.0
    } else {
      (x_high - x_low) / (2.0 * size.x)
    },
    if size.y <= 0.0 {
      0.0
    } else {
      (y_high - y_low) / (2.0 * size.y)
    },
    if size.z <= 0.0 {
      0.0
    } else {
      (z_high - z_low) / (2.0 * size.z)
    },
  ).add(Vector3::zero().scale(center * 0.0))
}

///|
/// Computes the discrete Laplacian of a mesh voxel.
pub fn mesh_laplacian(mesh : Mesh3D, index : VoxelIndex) -> Double {
  let center = mesh.score_at(index)
  let x = mesh.score_at({ i: index.i - 1, j: index.j, k: index.k }) +
    mesh.score_at({ i: index.i + 1, j: index.j, k: index.k })
  let y = mesh.score_at({ i: index.i, j: index.j - 1, k: index.k }) +
    mesh.score_at({ i: index.i, j: index.j + 1, k: index.k })
  let z = mesh.score_at({ i: index.i, j: index.j, k: index.k - 1 }) +
    mesh.score_at({ i: index.i, j: index.j, k: index.k + 1 })
  let size = mesh.cell_size()
  let dx = if size.x <= 0.0 {
    0.0
  } else {
    (x - 2.0 * center) / (size.x * size.x)
  }
  let dy = if size.y <= 0.0 {
    0.0
  } else {
    (y - 2.0 * center) / (size.y * size.y)
  }
  let dz = if size.z <= 0.0 {
    0.0
  } else {
    (z - 2.0 * center) / (size.z * size.z)
  }
  dx + dy + dz
}

///|
/// Applies a compact 3D box filter to a mesh and returns flat scores.
pub fn mesh_box_filter(mesh : Mesh3D, radius : Int) -> Array[Double] {
  let width = radius.max(0)
  let result = Array::make(mesh.scores.length(), 0.0)
  let mut k = 0
  while k < mesh.cells_z {
    let mut j = 0
    while j < mesh.cells_y {
      let mut i = 0
      while i < mesh.cells_x {
        let mut total = 0.0
        let mut count = 0
        let mut kk = k - width
        while kk <= k + width {
          let mut jj = j - width
          while jj <= j + width {
            let mut ii = i - width
            while ii <= i + width {
              let value = mesh.score_at({ i: ii, j: jj, k: kk })
              total = total + value
              count = count + 1
              ii = ii + 1
            }
            jj = jj + 1
          }
          kk = kk + 1
        }
        result[(k * mesh.cells_y + j) * mesh.cells_x + i] = safe_ratio(
          total,
          count.to_double(),
        )
        i = i + 1
      }
      j = j + 1
    }
    k = k + 1
  }
  result
}

///|
/// Computes a score-weighted centroid.
pub fn mesh_centroid(mesh : Mesh3D) -> Vector3 {
  let mut weighted = Vector3::zero()
  let mut total = 0.0
  let mut flat = 0
  while flat < mesh.scores.length() {
    let i = flat % mesh.cells_x
    let layer = flat / mesh.cells_x
    let j = layer % mesh.cells_y
    let k = layer / mesh.cells_y
    let value = mesh.scores[flat]
    weighted = weighted.add(mesh.center_at({ i, j, k }).scale(value))
    total = total + value
    flat = flat + 1
  }
  if total.abs() <= 1.0e-30 {
    Vector3::zero()
  } else {
    weighted.scale(1.0 / total)
  }
}

///|
/// Computes score-weighted coordinate variance around the mesh centroid.
pub fn mesh_spatial_variance(mesh : Mesh3D) -> Vector3 {
  let center = mesh_centroid(mesh)
  let mut variance = Vector3::zero()
  let mut total = 0.0
  let mut flat = 0
  while flat < mesh.scores.length() {
    let i = flat % mesh.cells_x
    let layer = flat / mesh.cells_x
    let j = layer % mesh.cells_y
    let k = layer / mesh.cells_y
    let delta = mesh.center_at({ i, j, k }).subtract(center)
    let value = mesh.scores[flat].max(0.0)
    variance = variance.add(
      Vector3::new(delta.x * delta.x, delta.y * delta.y, delta.z * delta.z).scale(
        value,
      ),
    )
    total = total + value
    flat = flat + 1
  }
  if total <= 0.0 {
    Vector3::zero()
  } else {
    variance.scale(1.0 / total)
  }
}

///|
/// Integrates mesh scores along a ray using midpoint sampling.
pub fn mesh_ray_integral(
  mesh : Mesh3D,
  ray : Ray3D,
  distance_cm : Double,
  samples : Int,
) -> Double {
  let count = samples.max(1)
  let step = distance_cm.max(0.0) / count.to_double()
  let mut total = 0.0
  let mut i = 0
  while i < count {
    let point = ray.origin.add(
      ray.direction.scale((i.to_double() + 0.5) * step),
    )
    total = total + mesh.trilinear(point) * step
    i = i + 1
  }
  total
}

///|
/// Deposits every event in a recorded history into a field mesh.
pub fn deposit_history_events(
  mesh : Mesh3D,
  history : TransportHistory,
) -> Unit {
  let mut i = 0
  while i < history.events.length() {
    let event = history.events[i]
    mesh.deposit(event.position, event.deposited_energy)
    i = i + 1
  }
}

///|
/// Deposits all recorded histories into a field mesh.
pub fn deposit_transport_histories(
  mesh : Mesh3D,
  result : TransportResult,
) -> Unit {
  let mut i = 0
  while i < result.recorded_histories.length() {
    deposit_history_events(mesh, result.recorded_histories[i])
    i = i + 1
  }
}

///|
/// Converts a mesh score into an average per incident history.
pub fn mesh_per_history(mesh : Mesh3D, histories : Int) -> Array[Double] {
  let denominator = histories.max(1).to_double()
  affine_series(mesh.scores, 1.0 / denominator, 0.0)
}

///|
/// Converts a mesh energy score into a dose-rate field.
pub fn mesh_dose_rate(
  mesh : Mesh3D,
  material : Material,
  source_rate_per_second : Double,
  histories : Int,
) -> Array[Double] {
  let per_history = mesh_per_history(mesh, histories)
  let mass = mesh.cell_size().x.abs() *
    mesh.cell_size().y.abs() *
    mesh.cell_size().z.abs() *
    material.density
  let result = Array::make(per_history.length(), 0.0)
  let mut i = 0
  while i < result.length() {
    result[i] = dose_rate_from_deposition(
      per_history[i],
      source_rate_per_second,
      mass,
    )
    i = i + 1
  }
  result
}

///|
/// Returns the maximum dose cell from a flat field.
pub fn field_maximum(values : Array[Double]) -> (Int, Double) {
  if values.length() == 0 {
    return (-1, 0.0)
  }
  let mut index = 0
  let mut value = values[0]
  let mut i = 1
  while i < values.length() {
    if values[i] > value {
      index = i
      value = values[i]
    }
    i = i + 1
  }
  (index, value)
}

///|
/// Returns a threshold mask for a flat field.
pub fn field_threshold_mask(
  values : Array[Double],
  threshold : Double,
) -> Array[Bool] {
  let result = []
  let mut i = 0
  while i < values.length() {
    result.push(values[i] >= threshold)
    i = i + 1
  }
  result
}

///|
/// Returns a normalized cumulative depth profile from z projections.
pub fn mesh_depth_profile(
  mesh : Mesh3D,
  histories : Int,
) -> Array[(Double, Double)] {
  let projection = mesh_projection(mesh, "z")
  let size = mesh.cell_size()
  let result = []
  let denominator = histories.max(1).to_double()
  let mut i = 0
  while i < projection.length() {
    result.push(
      (
        mesh.minimum.z + (i.to_double() + 0.5) * size.z,
        projection[i] / denominator,
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Returns a compact field summary.
pub fn field_summary(mesh : Mesh3D) -> String {
  let maximum = mesh.maximum()
  "cells=" +
  mesh.cell_count().to_string() +
  ",total=" +
  mesh.total_score().to_string() +
  ",maximum=" +
  maximum.score.to_string() +
  ",centroid_z=" +
  mesh_centroid(mesh).z.to_string()
}
