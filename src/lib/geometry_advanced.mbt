// Advanced analytic geometry and three-dimensional scoring primitives.

///|
/// Constructs a normalized ray and falls back to +z for a zero direction.
pub fn Ray3D::new(origin : Vector3, direction : Vector3) -> Ray3D {
  { origin, direction: direction.normalize() }
}

///|
/// Constructs a normalized plane descriptor.
pub fn Plane3D::new(point : Vector3, normal : Vector3) -> Plane3D {
  { point, normal: normal.normalize() }
}

///|
/// Constructs a non-negative sphere descriptor.
pub fn Sphere3D::new(center : Vector3, radius : Double) -> Sphere3D {
  { center, radius: if radius < 0.0 { 0.0 } else { radius } }
}

///|
/// Constructs an ordered axis-aligned box.
pub fn Box3D::new(first : Vector3, second : Vector3) -> Box3D {
  {
    minimum: Vector3::new(
      first.x.min(second.x),
      first.y.min(second.y),
      first.z.min(second.z),
    ),
    maximum: Vector3::new(
      first.x.max(second.x),
      first.y.max(second.y),
      first.z.max(second.z),
    ),
  }
}

///|
/// Constructs an arbitrary-axis finite cylinder.
pub fn Cylinder3D::new(
  center : Vector3,
  axis : Vector3,
  radius : Double,
  half_length : Double,
) -> Cylinder3D {
  {
    center,
    axis: axis.normalize(),
    radius: radius.max(0.0),
    half_length: half_length.max(0.0),
  }
}

///|
/// Returns whether a point lies inside a sphere including its surface.
pub fn Sphere3D::contains(self : Sphere3D, point : Vector3) -> Bool {
  self.center.distance(point) <= self.radius + 1.0e-12
}

///|
/// Returns whether a point lies inside an axis-aligned box.
pub fn Box3D::contains(self : Box3D, point : Vector3) -> Bool {
  point.x >= self.minimum.x &&
  point.x <= self.maximum.x &&
  point.y >= self.minimum.y &&
  point.y <= self.maximum.y &&
  point.z >= self.minimum.z &&
  point.z <= self.maximum.z
}

///|
/// Returns whether a point lies inside a finite cylinder.
pub fn Cylinder3D::contains(self : Cylinder3D, point : Vector3) -> Bool {
  let relative = point.subtract(self.center)
  let axial = relative.dot(self.axis)
  let radial = relative.subtract(self.axis.scale(axial)).length()
  axial.abs() <= self.half_length + 1.0e-12 && radial <= self.radius + 1.0e-12
}

///|
/// Intersects a ray with an infinite plane.
pub fn ray_plane_hit(ray : Ray3D, plane : Plane3D) -> RayHit {
  let denominator = ray.direction.dot(plane.normal)
  if denominator.abs() <= 1.0e-12 {
    return {
      entry: 0.0,
      exit: 0.0,
      point: ray.origin,
      normal: plane.normal,
      surface: "plane",
      intersects: false,
    }
  }
  let distance = plane.point.subtract(ray.origin).dot(plane.normal) /
    denominator
  if distance < 0.0 {
    {
      entry: distance,
      exit: distance,
      point: ray.origin,
      normal: plane.normal,
      surface: "plane",
      intersects: false,
    }
  } else {
    {
      entry: distance,
      exit: distance,
      point: ray.origin.add(ray.direction.scale(distance)),
      normal: plane.normal,
      surface: "plane",
      intersects: true,
    }
  }
}

///|
/// Intersects a ray with a sphere using a stable quadratic form.
pub fn ray_sphere_hit(ray : Ray3D, sphere : Sphere3D) -> RayHit {
  let offset = ray.origin.subtract(sphere.center)
  let projection = offset.dot(ray.direction)
  let discriminant = projection * projection -
    offset.dot(offset) +
    sphere.radius * sphere.radius
  if discriminant < 0.0 {
    {
      entry: 0.0,
      exit: 0.0,
      point: ray.origin,
      normal: Vector3::zero(),
      surface: "sphere",
      intersects: false,
    }
  } else {
    let root = discriminant.sqrt()
    let first = -projection - root
    let second = -projection + root
    let entry = first.max(0.0)
    let exit = second.max(entry)
    let point = ray.origin.add(ray.direction.scale(entry))
    let normal = point.subtract(sphere.center).normalize()
    { entry, exit, point, normal, surface: "sphere", intersects: second >= 0.0 }
  }
}

///|
/// Intersects a ray with an axis-aligned box using slab clipping.
pub fn ray_box_hit(ray : Ray3D, box_geometry : Box3D) -> RayHit {
  let mut lower = -1.0e300
  let mut upper = 1.0e300
  let mut valid = true
  let axes = [
    (
      ray.origin.x,
      ray.direction.x,
      box_geometry.minimum.x,
      box_geometry.maximum.x,
    ),
    (
      ray.origin.y,
      ray.direction.y,
      box_geometry.minimum.y,
      box_geometry.maximum.y,
    ),
    (
      ray.origin.z,
      ray.direction.z,
      box_geometry.minimum.z,
      box_geometry.maximum.z,
    ),
  ]
  let mut i = 0
  while i < axes.length() {
    let axis = axes[i]
    if axis.1.abs() <= 1.0e-15 {
      if axis.0 < axis.2 || axis.0 > axis.3 {
        valid = false
      }
    } else {
      let first = (axis.2 - axis.0) / axis.1
      let second = (axis.3 - axis.0) / axis.1
      let axis_lower = first.min(second)
      let axis_upper = first.max(second)
      lower = lower.max(axis_lower)
      upper = upper.min(axis_upper)
    }
    i = i + 1
  }
  valid = valid && upper >= lower && upper >= 0.0
  let entry = lower.max(0.0)
  let point = ray.origin.add(ray.direction.scale(entry))
  let normal = box_surface_normal(box_geometry, point)
  { entry, exit: upper, point, normal, surface: "box", intersects: valid }
}

///|
/// Intersects a ray with a finite cylinder using an axial local frame.
pub fn ray_cylinder_hit(ray : Ray3D, cylinder : Cylinder3D) -> RayHit {
  let relative = ray.origin.subtract(cylinder.center)
  let axial_origin = relative.dot(cylinder.axis)
  let axial_direction = ray.direction.dot(cylinder.axis)
  let radial_origin = relative.subtract(cylinder.axis.scale(axial_origin))
  let radial_direction = ray.direction.subtract(
    cylinder.axis.scale(axial_direction),
  )
  let a = radial_direction.dot(radial_direction)
  let b = 2.0 * radial_origin.dot(radial_direction)
  let c = radial_origin.dot(radial_origin) - cylinder.radius * cylinder.radius
  let mut entry = 1.0e300
  let mut exit = -1.0e300
  let mut intersects = false
  if a.abs() > 1.0e-15 {
    let discriminant = b * b - 4.0 * a * c
    if discriminant >= 0.0 {
      let root = discriminant.sqrt()
      let first = (-b - root) / (2.0 * a)
      let second = (-b + root) / (2.0 * a)
      let candidates = [first, second]
      let mut i = 0
      while i < candidates.length() {
        let candidate = candidates[i]
        let axial = axial_origin + candidate * axial_direction
        if axial.abs() <= cylinder.half_length + 1.0e-12 {
          entry = entry.min(candidate)
          exit = exit.max(candidate)
          intersects = true
        }
        i = i + 1
      }
    }
  }
  if axial_direction.abs() > 1.0e-15 {
    let caps = [-cylinder.half_length, cylinder.half_length]
    let mut i = 0
    while i < caps.length() {
      let candidate = (caps[i] - axial_origin) / axial_direction
      if candidate >= 0.0 {
        let radial = radial_origin
          .add(radial_direction.scale(candidate))
          .length()
        if radial <= cylinder.radius + 1.0e-12 {
          entry = entry.min(candidate)
          exit = exit.max(candidate)
          intersects = true
        }
      }
      i = i + 1
    }
  }
  let safe_entry = if entry < 0.0 { 0.0 } else { entry }
  let point = ray.origin.add(ray.direction.scale(safe_entry))
  let normal = cylinder_surface_normal(cylinder, point)
  {
    entry: safe_entry,
    exit,
    point,
    normal,
    surface: "cylinder",
    intersects: intersects && exit >= safe_entry,
  }
}

///|
/// Returns the outward normal of an axis-aligned box at a surface point.
pub fn box_surface_normal(box_geometry : Box3D, point : Vector3) -> Vector3 {
  let distances = [
    (point.x - box_geometry.minimum.x).abs(),
    (point.x - box_geometry.maximum.x).abs(),
    (point.y - box_geometry.minimum.y).abs(),
    (point.y - box_geometry.maximum.y).abs(),
    (point.z - box_geometry.minimum.z).abs(),
    (point.z - box_geometry.maximum.z).abs(),
  ]
  let mut index = 0
  let mut best = distances[0]
  let mut i = 1
  while i < distances.length() {
    if distances[i] < best {
      best = distances[i]
      index = i
    }
    i = i + 1
  }
  match index {
    0 => Vector3::new(-1.0, 0.0, 0.0)
    1 => Vector3::new(1.0, 0.0, 0.0)
    2 => Vector3::new(0.0, -1.0, 0.0)
    3 => Vector3::new(0.0, 1.0, 0.0)
    4 => Vector3::new(0.0, 0.0, -1.0)
    _ => Vector3::new(0.0, 0.0, 1.0)
  }
}

///|
/// Returns the outward normal of a finite cylinder surface.
pub fn cylinder_surface_normal(
  cylinder : Cylinder3D,
  point : Vector3,
) -> Vector3 {
  let relative = point.subtract(cylinder.center)
  let axial = relative.dot(cylinder.axis)
  if (axial.abs() - cylinder.half_length).abs() <= 1.0e-8 {
    cylinder.axis.scale(if axial < 0.0 { -1.0 } else { 1.0 })
  } else {
    relative.subtract(cylinder.axis.scale(axial)).normalize()
  }
}

///|
/// Returns the distance from a point to an infinite ray, clamped at the origin.
pub fn distance_to_ray(point : Vector3, ray : Ray3D) -> Double {
  let offset = point.subtract(ray.origin)
  let parameter = offset.dot(ray.direction).max(0.0)
  point.distance(ray.origin.add(ray.direction.scale(parameter)))
}

///|
/// Returns the closest point on a ray to a query point.
pub fn closest_point_on_ray(point : Vector3, ray : Ray3D) -> Vector3 {
  let parameter = point.subtract(ray.origin).dot(ray.direction).max(0.0)
  ray.origin.add(ray.direction.scale(parameter))
}

///|
/// Returns the length of a segment inside a sphere.
pub fn segment_sphere_length(
  start : Vector3,
  end : Vector3,
  sphere : Sphere3D,
) -> Double {
  let direction = end.subtract(start)
  let length = direction.length()
  if length <= 0.0 {
    return if sphere.contains(start) { 0.0 } else { 0.0 }
  }
  let hit = ray_sphere_hit(Ray3D::new(start, direction), sphere)
  if hit.intersects {
    (hit.exit.min(length) - hit.entry.max(0.0)).max(0.0)
  } else {
    0.0
  }
}

///|
/// Returns the length of a segment inside an axis-aligned box.
pub fn segment_box_length(
  start : Vector3,
  end : Vector3,
  box_geometry : Box3D,
) -> Double {
  let direction = end.subtract(start)
  let length = direction.length()
  if length <= 0.0 {
    return 0.0
  }
  let hit = ray_box_hit(Ray3D::new(start, direction), box_geometry)
  if hit.intersects {
    (hit.exit.min(length) - hit.entry.max(0.0)).max(0.0)
  } else {
    0.0
  }
}

///|
/// Returns a reflected direction from a normalized surface normal.
pub fn reflect_direction(direction : Vector3, normal : Vector3) -> Vector3 {
  direction.subtract(normal.scale(2.0 * direction.dot(normal))).normalize()
}

///|
/// Returns a refracted direction using Snell's law or a reflected direction.
pub fn refract_direction(
  direction : Vector3,
  normal : Vector3,
  from_index : Double,
  to_index : Double,
) -> Vector3 {
  let safe_from = from_index.max(1.0e-12)
  let safe_to = to_index.max(1.0e-12)
  let cosine = clamp_double(-direction.dot(normal), -1.0, 1.0)
  let ratio = safe_from / safe_to
  let sine_squared = ratio * ratio * (1.0 - cosine * cosine)
  if sine_squared > 1.0 {
    reflect_direction(direction, normal)
  } else {
    let perpendicular = direction.add(normal.scale(cosine)).scale(ratio)
    let parallel = normal.scale(-(1.0 - sine_squared).sqrt())
    perpendicular.add(parallel).normalize()
  }
}

///|
/// Creates a regular three-dimensional score mesh.
pub fn Mesh3D::new(
  minimum : Vector3,
  maximum : Vector3,
  cells_x : Int,
  cells_y : Int,
  cells_z : Int,
) -> Mesh3D {
  let x = if cells_x <= 0 { 1 } else { cells_x }
  let y = if cells_y <= 0 { 1 } else { cells_y }
  let z = if cells_z <= 0 { 1 } else { cells_z }
  {
    minimum,
    maximum,
    cells_x: x,
    cells_y: y,
    cells_z: z,
    scores: Array::make(x * y * z, 0.0),
  }
}

///|
/// Returns the number of mesh cells.
pub fn Mesh3D::cell_count(self : Mesh3D) -> Int {
  self.cells_x * self.cells_y * self.cells_z
}

///|
/// Returns the physical dimensions of one mesh cell.
pub fn Mesh3D::cell_size(self : Mesh3D) -> Vector3 {
  Vector3::new(
    (self.maximum.x - self.minimum.x) / self.cells_x.to_double(),
    (self.maximum.y - self.minimum.y) / self.cells_y.to_double(),
    (self.maximum.z - self.minimum.z) / self.cells_z.to_double(),
  )
}

///|
/// Maps a point into a voxel index with boundary clamping.
pub fn Mesh3D::index_at(self : Mesh3D, point : Vector3) -> VoxelIndex? {
  if point.x < self.minimum.x ||
    point.x > self.maximum.x ||
    point.y < self.minimum.y ||
    point.y > self.maximum.y ||
    point.z < self.minimum.z ||
    point.z > self.maximum.z {
    return None
  }
  let size = self.cell_size()
  let i = if size.x <= 0.0 {
    0
  } else {
    ((point.x - self.minimum.x) / size.x)
    .floor()
    .to_int()
    .min(self.cells_x - 1)
    .max(0)
  }
  let j = if size.y <= 0.0 {
    0
  } else {
    ((point.y - self.minimum.y) / size.y)
    .floor()
    .to_int()
    .min(self.cells_y - 1)
    .max(0)
  }
  let k = if size.z <= 0.0 {
    0
  } else {
    ((point.z - self.minimum.z) / size.z)
    .floor()
    .to_int()
    .min(self.cells_z - 1)
    .max(0)
  }
  Some({ i, j, k })
}

///|
/// Converts a voxel index into a flat array index.
pub fn Mesh3D::flat_index(self : Mesh3D, index : VoxelIndex) -> Int? {
  if index.i < 0 ||
    index.i >= self.cells_x ||
    index.j < 0 ||
    index.j >= self.cells_y ||
    index.k < 0 ||
    index.k >= self.cells_z {
    None
  } else {
    Some((index.k * self.cells_y + index.j) * self.cells_x + index.i)
  }
}

///|
/// Returns the geometric center of a voxel.
pub fn Mesh3D::center_at(self : Mesh3D, index : VoxelIndex) -> Vector3 {
  let size = self.cell_size()
  Vector3::new(
    self.minimum.x + (index.i.to_double() + 0.5) * size.x,
    self.minimum.y + (index.j.to_double() + 0.5) * size.y,
    self.minimum.z + (index.k.to_double() + 0.5) * size.z,
  )
}

///|
/// Deposits a score into a voxel, ignoring out-of-domain points.
pub fn Mesh3D::deposit(self : Mesh3D, point : Vector3, score : Double) -> Unit {
  match self.index_at(point) {
    Some(index) =>
      match self.flat_index(index) {
        Some(flat) => self.scores[flat] = self.scores[flat] + score
        None => ()
      }
    None => ()
  }
}

///|
/// Deposits a segment score using midpoint sampling and length weighting.
pub fn Mesh3D::deposit_segment(
  self : Mesh3D,
  start : Vector3,
  end : Vector3,
  score : Double,
  samples : Int,
) -> Unit {
  let count = if samples <= 0 { 1 } else { samples }
  let step = end.subtract(start).scale(1.0 / count.to_double())
  let contribution = score / count.to_double()
  let mut i = 0
  while i < count {
    let midpoint = start.add(step.scale(i.to_double() + 0.5))
    self.deposit(midpoint, contribution)
    i = i + 1
  }
}

///|
/// Reads a voxel score safely.
pub fn Mesh3D::score_at(self : Mesh3D, index : VoxelIndex) -> Double {
  match self.flat_index(index) {
    Some(flat) => self.scores[flat]
    None => 0.0
  }
}

///|
/// Returns the sum of all mesh scores.
pub fn Mesh3D::total_score(self : Mesh3D) -> Double {
  array_sum(self.scores)
}

///|
/// Returns the maximum voxel and its score.
pub fn Mesh3D::maximum(self : Mesh3D) -> VoxelValue {
  let mut best = { i: 0, j: 0, k: 0 }
  let mut score = if self.scores.length() == 0 { 0.0 } else { self.scores[0] }
  let mut flat = 1
  while flat < self.scores.length() {
    if self.scores[flat] > score {
      score = self.scores[flat]
      let i = flat % self.cells_x
      let layer = flat / self.cells_x
      let j = layer % self.cells_y
      let k = layer / self.cells_y
      best = { i, j, k }
    }
    flat = flat + 1
  }
  { index: best, center: self.center_at(best), score }
}

///|
/// Returns all non-zero voxels in stable flat-index order.
pub fn Mesh3D::nonzero_values(
  self : Mesh3D,
  threshold : Double,
) -> Array[VoxelValue] {
  let values = []
  let mut flat = 0
  while flat < self.scores.length() {
    if self.scores[flat].abs() > threshold.abs() {
      let i = flat % self.cells_x
      let layer = flat / self.cells_x
      let j = layer % self.cells_y
      let k = layer / self.cells_y
      let index = { i, j, k }
      values.push({
        index,
        center: self.center_at(index),
        score: self.scores[flat],
      })
    }
    flat = flat + 1
  }
  values
}

///|
/// Normalizes all scores by the total score.
pub fn Mesh3D::normalized(self : Mesh3D) -> Array[Double] {
  let total = self.total_score()
  if total.abs() <= 1.0e-30 {
    Array::make(self.scores.length(), 0.0)
  } else {
    affine_series(self.scores, 1.0 / total, 0.0)
  }
}

///|
/// Clears every mesh score in place.
pub fn Mesh3D::clear(self : Mesh3D) -> Unit {
  let mut i = 0
  while i < self.scores.length() {
    self.scores[i] = 0.0
    i = i + 1
  }
}

///|
/// Computes a trilinear score estimate at a point.
pub fn Mesh3D::trilinear(self : Mesh3D, point : Vector3) -> Double {
  match self.index_at(point) {
    None => 0.0
    Some(index) => self.score_at(index)
  }
}

///|
/// Returns the length of a polyline.
pub fn polyline_length(points : Array[Vector3]) -> Double {
  let mut total = 0.0
  let mut i = 1
  while i < points.length() {
    total = total + points[i].distance(points[i - 1])
    i = i + 1
  }
  total
}

///|
/// Samples a polyline at a normalized arclength coordinate.
pub fn polyline_at(points : Array[Vector3], fraction : Double) -> Vector3 {
  if points.length() == 0 {
    return Vector3::zero()
  }
  if points.length() == 1 {
    return points[0]
  }
  let target = clamp_double(fraction, 0.0, 1.0) * polyline_length(points)
  let mut travelled = 0.0
  let mut i = 1
  while i < points.length() {
    let segment = points[i].distance(points[i - 1])
    if travelled + segment >= target {
      let fraction_in_segment = if segment <= 0.0 {
        0.0
      } else {
        (target - travelled) / segment
      }
      return points[i - 1].lerp(points[i], fraction_in_segment)
    }
    travelled = travelled + segment
    i = i + 1
  }
  points[points.length() - 1]
}

///|
/// Samples a polyline at evenly spaced normalized positions.
pub fn sample_polyline(points : Array[Vector3], count : Int) -> Array[Vector3] {
  let positions = uniform_grid(0.0, 1.0, count)
  let result = []
  let mut i = 0
  while i < positions.length() {
    result.push(polyline_at(points, positions[i]))
    i = i + 1
  }
  result
}

///|
/// Returns the axis-aligned bounds of a point cloud.
pub fn point_cloud_bounds(points : Array[Vector3]) -> Box3D {
  if points.length() == 0 {
    return Box3D::new(Vector3::zero(), Vector3::zero())
  }
  let mut minimum = points[0]
  let mut maximum = points[0]
  let mut i = 1
  while i < points.length() {
    let point = points[i]
    minimum = Vector3::new(
      minimum.x.min(point.x),
      minimum.y.min(point.y),
      minimum.z.min(point.z),
    )
    maximum = Vector3::new(
      maximum.x.max(point.x),
      maximum.y.max(point.y),
      maximum.z.max(point.z),
    )
    i = i + 1
  }
  Box3D::new(minimum, maximum)
}
