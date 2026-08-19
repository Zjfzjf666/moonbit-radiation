// Geometry query composition for transport boundaries and detector layouts.

///|
/// Returns whether a ray intersects any of a set of spheres.
pub fn ray_hits_any_sphere(ray : Ray3D, spheres : Array[Sphere3D]) -> Bool {
  let mut hit = false
  let mut i = 0
  while i < spheres.length() && !hit {
    hit = ray_sphere_hit(ray, spheres[i]).intersects
    i = i + 1
  }
  hit
}

///|
/// Returns the nearest positive sphere hit.
pub fn nearest_sphere_hit(ray : Ray3D, spheres : Array[Sphere3D]) -> RayHit? {
  let mut result : RayHit? = None
  let mut distance = 1.0e300
  let mut i = 0
  while i < spheres.length() {
    let hit = ray_sphere_hit(ray, spheres[i])
    if hit.intersects && hit.entry < distance {
      distance = hit.entry
      result = Some(hit)
    }
    i = i + 1
  }
  result
}

///|
/// Returns the nearest positive box hit.
pub fn nearest_box_hit(ray : Ray3D, boxes : Array[Box3D]) -> RayHit? {
  let mut result : RayHit? = None
  let mut distance = 1.0e300
  let mut i = 0
  while i < boxes.length() {
    let hit = ray_box_hit(ray, boxes[i])
    if hit.intersects && hit.entry < distance {
      distance = hit.entry
      result = Some(hit)
    }
    i = i + 1
  }
  result
}

///|
/// Returns the farthest exit distance among intersected boxes.
pub fn aggregate_box_exit(ray : Ray3D, boxes : Array[Box3D]) -> Double {
  let mut result = 0.0
  let mut i = 0
  while i < boxes.length() {
    let hit = ray_box_hit(ray, boxes[i])
    if hit.intersects {
      result = result.max(hit.exit)
    }
    i = i + 1
  }
  result
}

///|
/// Returns the total segment length through a set of boxes.
pub fn segment_box_union_length(
  start : Vector3,
  end : Vector3,
  boxes : Array[Box3D],
) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < boxes.length() {
    total = total + segment_box_length(start, end, boxes[i])
    i = i + 1
  }
  total
}

///|
/// Returns the total segment length through a set of spheres.
pub fn segment_sphere_union_length(
  start : Vector3,
  end : Vector3,
  spheres : Array[Sphere3D],
) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < spheres.length() {
    total = total + segment_sphere_length(start, end, spheres[i])
    i = i + 1
  }
  total
}

///|
/// Builds a boundary crossing table for a ray and boxes.
pub fn ray_box_crossing_table(
  ray : Ray3D,
  boxes : Array[Box3D],
) -> Array[(Int, Double, Double)] {
  let result = []
  let mut i = 0
  while i < boxes.length() {
    let hit = ray_box_hit(ray, boxes[i])
    if hit.intersects {
      result.push((i, hit.entry, hit.exit))
    }
    i = i + 1
  }
  result
}

///|
/// Returns a detector placement point on a sphere at polar coordinates.
pub fn spherical_detector_position(
  center : Vector3,
  radius : Double,
  polar : Double,
  azimuth : Double,
) -> Vector3 {
  center.add(
    Vector3::new(
      @math.sin(polar) * @math.cos(azimuth),
      @math.sin(polar) * @math.sin(azimuth),
      @math.cos(polar),
    ).scale(radius.max(0.0)),
  )
}

///|
/// Returns a ray directed toward a spherical detector placement.
pub fn ray_to_detector(source : Vector3, detector_center : Vector3) -> Ray3D {
  ray_between(source, detector_center)
}

///|
/// Computes a source-to-detector distance table.
pub fn detector_distance_table(
  source : Vector3,
  detector_positions : Array[Vector3],
) -> Array[Double] {
  detector_positions.map(position => source.distance(position))
}

///|
/// Computes inverse-square geometric weights for detector positions.
pub fn detector_geometric_weights(
  source : Vector3,
  detector_positions : Array[Vector3],
) -> Array[Double] {
  detector_distance_table(source, detector_positions).map(distance => {
    safe_ratio(1.0, distance * distance)
  })
}

///|
/// Returns weighted detector positions by inverse-square fluence.
pub fn weighted_detector_centroid(
  source : Vector3,
  detector_positions : Array[Vector3],
) -> Vector3 {
  let weights = detector_geometric_weights(source, detector_positions)
  let mut total = Vector3::zero()
  let mut denominator = 0.0
  let mut i = 0
  while i < detector_positions.length() {
    total = total.add(detector_positions[i].scale(weights[i]))
    denominator = denominator + weights[i]
    i = i + 1
  }
  if denominator <= 0.0 {
    Vector3::zero()
  } else {
    total.scale(1.0 / denominator)
  }
}

///|
/// Returns a translated box footprint around a detector position.
pub fn detector_footprint(
  center : Vector3,
  width_cm : Double,
  height_cm : Double,
  depth_cm : Double,
) -> Box3D {
  Box3D::new(
    center.subtract(Vector3::new(width_cm, height_cm, depth_cm).scale(0.5)),
    center.add(Vector3::new(width_cm, height_cm, depth_cm).scale(0.5)),
  )
}

///|
/// Returns whether every position lies inside a detector footprint.
pub fn all_positions_inside(points : Array[Vector3], geometry : Box3D) -> Bool {
  points.all(point => geometry.contains(point))
}

///|
/// Computes a geometry QA summary.
pub fn geometry_query_summary(
  source : Vector3,
  detector_positions : Array[Vector3],
) -> String {
  let weights = detector_geometric_weights(source, detector_positions)
  "detectors=" +
  detector_positions.length().to_string() +
  ",weight_sum=" +
  array_sum(weights).to_string() +
  ",centroid_z=" +
  weighted_detector_centroid(source, detector_positions).z.to_string()
}
