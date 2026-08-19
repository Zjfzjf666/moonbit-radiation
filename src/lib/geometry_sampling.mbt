// Deterministic geometry sampling and surface/volume estimators.

///|
/// Returns the volume of a sphere.
pub fn sphere_volume(sphere : Sphere3D) -> Double {
  4.0 / 3.0 * @math.PI * sphere.radius * sphere.radius * sphere.radius
}

///|
/// Returns the surface area of a sphere.
pub fn sphere_surface_area(sphere : Sphere3D) -> Double {
  4.0 * @math.PI * sphere.radius * sphere.radius
}

///|
/// Returns the volume of an axis-aligned box.
pub fn box_volume(box_geometry : Box3D) -> Double {
  (box_geometry.maximum.x - box_geometry.minimum.x).max(0.0) *
  (box_geometry.maximum.y - box_geometry.minimum.y).max(0.0) *
  (box_geometry.maximum.z - box_geometry.minimum.z).max(0.0)
}

///|
/// Returns the surface area of an axis-aligned box.
pub fn box_surface_area(box_geometry : Box3D) -> Double {
  let dx = (box_geometry.maximum.x - box_geometry.minimum.x).max(0.0)
  let dy = (box_geometry.maximum.y - box_geometry.minimum.y).max(0.0)
  let dz = (box_geometry.maximum.z - box_geometry.minimum.z).max(0.0)
  2.0 * (dx * dy + dx * dz + dy * dz)
}

///|
/// Returns the volume of a finite cylinder.
pub fn cylinder_volume(cylinder : Cylinder3D) -> Double {
  @math.PI * cylinder.radius * cylinder.radius * (2.0 * cylinder.half_length)
}

///|
/// Returns the lateral-plus-cap surface area of a finite cylinder.
pub fn cylinder_surface_area(cylinder : Cylinder3D) -> Double {
  let radius = cylinder.radius
  let height = 2.0 * cylinder.half_length
  2.0 * @math.PI * radius * height + 2.0 * @math.PI * radius * radius
}

///|
/// Produces a deterministic Cartesian lattice inside a box.
pub fn sample_box_lattice(
  box_geometry : Box3D,
  nx : Int,
  ny : Int,
  nz : Int,
) -> Array[Vector3] {
  let x_count = nx.max(1)
  let y_count = ny.max(1)
  let z_count = nz.max(1)
  let result = []
  let mut i = 0
  while i < x_count {
    let fx = (i.to_double() + 0.5) / x_count.to_double()
    let mut j = 0
    while j < y_count {
      let fy = (j.to_double() + 0.5) / y_count.to_double()
      let mut k = 0
      while k < z_count {
        let fz = (k.to_double() + 0.5) / z_count.to_double()
        result.push(
          Vector3::new(
            box_geometry.minimum.x +
            fx * (box_geometry.maximum.x - box_geometry.minimum.x),
            box_geometry.minimum.y +
            fy * (box_geometry.maximum.y - box_geometry.minimum.y),
            box_geometry.minimum.z +
            fz * (box_geometry.maximum.z - box_geometry.minimum.z),
          ),
        )
        k = k + 1
      }
      j = j + 1
    }
    i = i + 1
  }
  result
}

///|
/// Produces a deterministic spherical shell sample using latitude bands.
pub fn sample_sphere_shell(
  sphere : Sphere3D,
  bands : Int,
  segments : Int,
) -> Array[Vector3] {
  let band_count = bands.max(1)
  let segment_count = segments.max(4)
  let result = []
  let mut i = 0
  while i < band_count {
    let polar = @math.PI * (i.to_double() + 0.5) / band_count.to_double()
    let mut j = 0
    while j < segment_count {
      let azimuth = 2.0 * @math.PI * j.to_double() / segment_count.to_double()
      result.push(
        sphere.center.add(
          Vector3::new(
            @math.sin(polar) * @math.cos(azimuth),
            @math.sin(polar) * @math.sin(azimuth),
            @math.cos(polar),
          ).scale(sphere.radius),
        ),
      )
      j = j + 1
    }
    i = i + 1
  }
  result
}

///|
/// Returns deterministic points on the lateral surface of a cylinder.
pub fn sample_cylinder_surface(
  cylinder : Cylinder3D,
  axial_samples : Int,
  angular_samples : Int,
) -> Array[Vector3] {
  let axial_count = axial_samples.max(1)
  let angular_count = angular_samples.max(4)
  let helper = if cylinder.axis.z.abs() < 0.9 {
    Vector3::new(0.0, 0.0, 1.0)
  } else {
    Vector3::new(1.0, 0.0, 0.0)
  }
  let basis_x = cylinder.axis.cross(helper).normalize()
  let basis_y = cylinder.axis.cross(basis_x).normalize()
  let result = []
  let mut i = 0
  while i < axial_count {
    let axial = -cylinder.half_length +
      2.0 *
      cylinder.half_length *
      (i.to_double() + 0.5) /
      axial_count.to_double()
    let mut j = 0
    while j < angular_count {
      let angle = 2.0 * @math.PI * j.to_double() / angular_count.to_double()
      let radial = basis_x
        .scale(@math.cos(angle) * cylinder.radius)
        .add(basis_y.scale(@math.sin(angle) * cylinder.radius))
      result.push(cylinder.center.add(cylinder.axis.scale(axial)).add(radial))
      j = j + 1
    }
    i = i + 1
  }
  result
}

///|
/// Returns the mean point of a non-empty point cloud.
pub fn point_cloud_mean(points : Array[Vector3]) -> Vector3 {
  if points.length() == 0 {
    return Vector3::zero()
  }
  let mut total = Vector3::zero()
  let mut i = 0
  while i < points.length() {
    total = total.add(points[i])
    i = i + 1
  }
  total.scale(1.0 / points.length().to_double())
}

///|
/// Returns the RMS radius around a point-cloud centroid.
pub fn point_cloud_radius(points : Array[Vector3]) -> Double {
  if points.length() == 0 {
    return 0.0
  }
  let center = point_cloud_mean(points)
  let mut total = 0.0
  let mut i = 0
  while i < points.length() {
    let distance = points[i].distance(center)
    total = total + distance * distance
    i = i + 1
  }
  (total / points.length().to_double()).sqrt()
}

///|
/// Estimates the fraction of a point cloud inside a volume.
pub fn point_cloud_containment(
  points : Array[Vector3],
  box_geometry : Box3D,
) -> Double {
  if points.length() == 0 {
    return 0.0
  }
  let mut count = 0
  let mut i = 0
  while i < points.length() {
    if box_geometry.contains(points[i]) {
      count = count + 1
    }
    i = i + 1
  }
  count.to_double() / points.length().to_double()
}

///|
/// Rotates points by a matrix around a specified origin.
pub fn transform_points(
  points : Array[Vector3],
  transform : AffineTransform,
) -> Array[Vector3] {
  points.map(point => transform_point(transform, point))
}

///|
/// Clips a polyline to a box and retains inside vertices.
pub fn clip_polyline_to_box(
  points : Array[Vector3],
  box_geometry : Box3D,
) -> Array[Vector3] {
  let result = []
  let mut i = 0
  while i < points.length() {
    if box_geometry.contains(points[i]) {
      result.push(points[i])
    }
    i = i + 1
  }
  result
}

///|
/// Deposits a constant line source onto a mesh by midpoint quadrature.
pub fn deposit_polyline(
  mesh : Mesh3D,
  points : Array[Vector3],
  total_score : Double,
) -> Unit {
  let length = polyline_length(points)
  if length <= 0.0 || points.length() < 2 {
    return
  }
  let mut i = 1
  while i < points.length() {
    let segment = points[i].subtract(points[i - 1])
    let segment_length = segment.length()
    let midpoint = points[i - 1].add(points[i]).scale(0.5)
    mesh.deposit_segment(
      points[i - 1],
      points[i],
      total_score * segment_length / length,
      4,
    )
    ignore(midpoint)
    i = i + 1
  }
}

///|
/// Returns a ray that points from one location to another.
pub fn ray_between(start : Vector3, end : Vector3) -> Ray3D {
  Ray3D::new(start, end.subtract(start))
}

///|
/// Returns the nearest point on a segment to a query point.
pub fn closest_point_on_segment(
  query : Vector3,
  start : Vector3,
  end : Vector3,
) -> Vector3 {
  let direction = end.subtract(start)
  let denominator = direction.dot(direction)
  let fraction = if denominator <= 0.0 {
    0.0
  } else {
    clamp_double(query.subtract(start).dot(direction) / denominator, 0.0, 1.0)
  }
  start.add(direction.scale(fraction))
}

///|
/// Computes the distance from a query point to a finite segment.
pub fn distance_to_segment(
  query : Vector3,
  start : Vector3,
  end : Vector3,
) -> Double {
  query.distance(closest_point_on_segment(query, start, end))
}

///|
/// Returns the fraction of a segment inside a sphere.
pub fn segment_sphere_fraction(
  start : Vector3,
  end : Vector3,
  sphere : Sphere3D,
) -> Double {
  safe_ratio(segment_sphere_length(start, end, sphere), start.distance(end))
}

///|
/// Returns the fraction of a segment inside a box.
pub fn segment_box_fraction(
  start : Vector3,
  end : Vector3,
  box_geometry : Box3D,
) -> Double {
  safe_ratio(segment_box_length(start, end, box_geometry), start.distance(end))
}

///|
/// Builds a score mesh from weighted sample points.
pub fn mesh_from_samples(
  minimum : Vector3,
  maximum : Vector3,
  cells_x : Int,
  cells_y : Int,
  cells_z : Int,
  points : Array[Vector3],
  weights : Array[Double],
) -> Mesh3D {
  let mesh = Mesh3D::new(minimum, maximum, cells_x, cells_y, cells_z)
  let mut i = 0
  while i < points.length() {
    let weight = if i < weights.length() { weights[i] } else { 1.0 }
    match mesh.index_at(points[i]) {
      Some(index) => mesh.deposit(mesh.center_at(index), weight)
      None => ()
    }
    i = i + 1
  }
  mesh
}

///|
/// Returns a deterministic geometry sampling summary.
pub fn geometry_sampling_summary(points : Array[Vector3]) -> String {
  "samples=" +
  points.length().to_string() +
  ",mean_radius=" +
  point_cloud_radius(points).to_string()
}
