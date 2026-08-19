// Auxiliary finite-geometry helpers for detector and collimator studies.

///|
/// Creates a transverse rectangular aperture.
pub fn RectangularAperture::new(
  half_width : Double,
  half_height : Double,
  center : Vector3,
  normal : Vector3,
) -> RectangularAperture {
  {
    half_width: if half_width < 0.0 {
      -half_width
    } else {
      half_width
    },
    half_height: if half_height < 0.0 {
      -half_height
    } else {
      half_height
    },
    center,
    normal: normal.normalize(),
  }
}

///|
/// Returns the rectangular aperture area in square centimetres.
pub fn RectangularAperture::area(self : RectangularAperture) -> Double {
  4.0 * self.half_width * self.half_height
}

///|
/// Tests whether a point is inside the transverse rectangle.
pub fn RectangularAperture::contains(
  self : RectangularAperture,
  point : Vector3,
) -> Bool {
  (point.x - self.center.x).abs() <= self.half_width &&
  (point.y - self.center.y).abs() <= self.half_height
}

///|
/// Computes the distance from a ray to the aperture plane.
pub fn RectangularAperture::plane_distance(
  self : RectangularAperture,
  origin : Vector3,
  direction : Vector3,
) -> Double? {
  let denominator = direction.dot(self.normal)
  if denominator.abs() <= 1.0e-14 {
    None
  } else {
    Some(self.center.subtract(origin).dot(self.normal) / denominator)
  }
}

///|
/// Creates a cylinder whose axis is normalized.
pub fn CylinderGeometry::new(
  radius : Double,
  length : Double,
  center : Vector3,
  axis : Vector3,
) -> CylinderGeometry {
  {
    radius: if radius < 0.0 {
      -radius
    } else {
      radius
    },
    length: if length < 0.0 {
      -length
    } else {
      length
    },
    center,
    axis: axis.normalize(),
  }
}

///|
/// Returns the cylinder volume in cubic centimetres.
pub fn CylinderGeometry::volume(self : CylinderGeometry) -> Double {
  3.141592653589793 * self.radius * self.radius * self.length
}

///|
/// Computes the ray interval through a cylinder aligned with the z axis.
pub fn CylinderGeometry::ray_interval(
  self : CylinderGeometry,
  origin : Vector3,
  direction : Vector3,
) -> RayInterval {
  let relative = origin.subtract(self.center)
  let a = direction.x * direction.x + direction.y * direction.y
  let b = 2.0 * (relative.x * direction.x + relative.y * direction.y)
  let c = relative.x * relative.x +
    relative.y * relative.y -
    self.radius * self.radius
  if a <= 1.0e-14 {
    return RayInterval::{ entry: 0.0, exit: 0.0, intersects: false }
  }
  let discriminant = b * b - 4.0 * a * c
  if discriminant < 0.0 {
    return RayInterval::{ entry: 0.0, exit: 0.0, intersects: false }
  }
  let root = discriminant.sqrt()
  let first = (-b - root) / (2.0 * a)
  let second = (-b + root) / (2.0 * a)
  let entry = if first < second { first } else { second }
  let exit = if first < second { second } else { first }
  let z0 = relative.z + entry * direction.z
  let z1 = relative.z + exit * direction.z
  let half = self.length * 0.5
  let clipped_entry = if entry < 0.0 { 0.0 } else { entry }
  let clipped_exit = if z0.abs() > half && z1.abs() > half { 0.0 } else { exit }
  RayInterval::{
    entry: clipped_entry,
    exit: clipped_exit,
    intersects: clipped_exit >= clipped_entry,
  }
}

///|
/// Returns a ray interval through an axis-aligned box.
pub fn ray_box_interval(
  origin : Vector3,
  direction : Vector3,
  minimum : Vector3,
  maximum : Vector3,
) -> RayInterval {
  let axis_interval = fn(
    o : Double,
    d : Double,
    lo : Double,
    hi : Double,
  ) -> (Double, Double, Bool) {
    if d.abs() <= 1.0e-14 {
      (-1.0e300, 1.0e300, o >= lo && o <= hi)
    } else {
      let first = (lo - o) / d
      let second = (hi - o) / d
      if first < second {
        (first, second, true)
      } else {
        (second, first, true)
      }
    }
  }
  let x = axis_interval(origin.x, direction.x, minimum.x, maximum.x)
  let y = axis_interval(origin.y, direction.y, minimum.y, maximum.y)
  let z = axis_interval(origin.z, direction.z, minimum.z, maximum.z)
  let entry = if x.0 > y.0 && x.0 > z.0 {
    x.0
  } else if y.0 > z.0 {
    y.0
  } else {
    z.0
  }
  let exit = if x.1 < y.1 && x.1 < z.1 {
    x.1
  } else if y.1 < z.1 {
    y.1
  } else {
    z.1
  }
  RayInterval::{
    entry: if entry < 0.0 {
      0.0
    } else {
      entry
    },
    exit,
    intersects: x.2 && y.2 && z.2 && exit >= entry,
  }
}

///|
/// Returns a rectangular footprint clipped by an axis-aligned detector box.
pub fn clipped_aperture_area(
  aperture : RectangularAperture,
  minimum : Vector3,
  maximum : Vector3,
) -> Double {
  let right_x = if aperture.center.x + aperture.half_width < maximum.x {
    aperture.center.x + aperture.half_width
  } else {
    maximum.x
  }
  let left_x = if aperture.center.x - aperture.half_width > minimum.x {
    aperture.center.x - aperture.half_width
  } else {
    minimum.x
  }
  let top_y = if aperture.center.y + aperture.half_height < maximum.y {
    aperture.center.y + aperture.half_height
  } else {
    maximum.y
  }
  let bottom_y = if aperture.center.y - aperture.half_height > minimum.y {
    aperture.center.y - aperture.half_height
  } else {
    minimum.y
  }
  let width = right_x - left_x
  let height = top_y - bottom_y
  if width <= 0.0 || height <= 0.0 {
    0.0
  } else {
    width * height
  }
}

///|
/// Returns the projected beam footprint for a distance and direction cosine.
pub fn projected_footprint_area(
  aperture : RectangularAperture,
  direction_cosine : Double,
) -> Double {
  let cosine = direction_cosine.abs()
  if cosine <= 1.0e-12 {
    0.0
  } else {
    aperture.area() / cosine
  }
}
