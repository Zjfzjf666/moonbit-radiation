// Layered geometry and vector utilities.

///|
/// Creates a shielding layer while keeping the public construction idiomatic.
pub fn ShieldingLayer::new(
  material : Material,
  thickness : Double,
) -> ShieldingLayer {
  { material, thickness: if thickness < 0.0 { 0.0 } else { thickness } }
}

///|
/// Creates an ordered slab stack from left to right along the z axis.
pub fn LayerStack::from_layers(layers : Array[ShieldingLayer]) -> LayerStack {
  let boundaries = []
  let mut z = 0.0
  let mut i = 0
  while i < layers.length() {
    let layer = layers[i]
    let end = z + (if layer.thickness < 0.0 { 0.0 } else { layer.thickness })
    boundaries.push(LayerBoundary::{
      index: i,
      start_z: z,
      end_z: end,
      material_name: layer.material.name,
    })
    z = end
    i = i + 1
  }
  { layers, boundaries, total_thickness: z }
}

///|
/// Returns the number of physical layers in the stack.
pub fn LayerStack::length(self : LayerStack) -> Int {
  self.layers.length()
}

///|
/// Returns the total slab thickness in centimetres.
pub fn LayerStack::thickness(self : LayerStack) -> Double {
  self.total_thickness
}

///|
/// Returns one layer by index, if the index is valid.
pub fn LayerStack::layer(self : LayerStack, index : Int) -> ShieldingLayer? {
  self.layers.get(index)
}

///|
/// Locates a z coordinate and reports its depth within the containing layer.
pub fn LayerStack::locate(self : LayerStack, z : Double) -> LayerLocation {
  if z < 0.0 {
    return LayerLocation::OutsideBefore
  }
  let mut i = 0
  while i < self.boundaries.length() {
    let boundary = self.boundaries[i]
    if z >= boundary.start_z && z < boundary.end_z {
      return LayerLocation::Inside(
        index=boundary.index,
        depth=z - boundary.start_z,
      )
    }
    i = i + 1
  }
  LayerLocation::OutsideAfter
}

///|
/// Returns the material at a coordinate, or None outside the slab.
pub fn LayerStack::material_at(
  self : LayerStack,
  z : Double,
) -> (Material, Int)? {
  match self.locate(z) {
    LayerLocation::Inside(index=i, depth=_) =>
      Some((self.layers[i].material, i))
    _ => None
  }
}

///|
/// Computes the integrated optical depth of the complete stack.
pub fn LayerStack::optical_depth(self : LayerStack, energy : Double) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < self.layers.length() {
    let layer = self.layers[i]
    total = total + layer.material.get_total_mu(energy) * layer.thickness
    i = i + 1
  }
  total
}

///|
/// Computes the next boundary reached by a ray moving along z.
pub fn LayerStack::next_boundary(
  self : LayerStack,
  position : Vector3,
  direction : Vector3,
) -> BoundaryDistance? {
  let dz = direction.z
  if dz.abs() < 1.0e-14 {
    return None
  }
  let location = self.locate(position.z)
  match location {
    LayerLocation::Inside(index=i, depth=_) => {
      let boundary = self.boundaries[i]
      let target = if dz > 0.0 { boundary.end_z } else { boundary.start_z }
      let distance = (target - position.z) / dz
      Some(BoundaryDistance::{
        distance: if distance < 0.0 {
          0.0
        } else {
          distance
        },
        boundary_z: target,
        leaving_index: i,
        direction: if dz > 0.0 {
          1
        } else {
          -1
        },
      })
    }
    LayerLocation::OutsideBefore =>
      if dz > 0.0 && self.boundaries.length() > 0 {
        let target = self.boundaries[0].start_z
        Some(BoundaryDistance::{
          distance: (target - position.z) / dz,
          boundary_z: target,
          leaving_index: -1,
          direction: 1,
        })
      } else {
        None
      }
    LayerLocation::OutsideAfter =>
      if dz < 0.0 && self.boundaries.length() > 0 {
        let target = self.boundaries[self.boundaries.length() - 1].end_z
        Some(BoundaryDistance::{
          distance: (target - position.z) / dz,
          boundary_z: target,
          leaving_index: self.boundaries.length(),
          direction: -1,
        })
      } else {
        None
      }
  }
}

///|
/// Returns the average density weighted by the physical thickness.
pub fn LayerStack::thickness_weighted_density(self : LayerStack) -> Double {
  if self.total_thickness <= 0.0 {
    return 0.0
  }
  let mut value = 0.0
  let mut i = 0
  while i < self.layers.length() {
    let layer = self.layers[i]
    value = value + layer.material.density * layer.thickness
    i = i + 1
  }
  value / self.total_thickness
}

///|
/// Returns the squared Euclidean norm of a vector.
pub fn Vector3::length_squared(self : Vector3) -> Double {
  self.x * self.x + self.y * self.y + self.z * self.z
}

///|
/// Subtracts another vector from this vector.
pub fn Vector3::subtract(self : Vector3, other : Vector3) -> Vector3 {
  { x: self.x - other.x, y: self.y - other.y, z: self.z - other.z }
}

///|
/// Computes the vector product of two vectors.
pub fn Vector3::cross(self : Vector3, other : Vector3) -> Vector3 {
  {
    x: self.y * other.z - self.z * other.y,
    y: self.z * other.x - self.x * other.z,
    z: self.x * other.y - self.y * other.x,
  }
}

///|
/// Computes the distance between two positions.
pub fn Vector3::distance(self : Vector3, other : Vector3) -> Double {
  self.subtract(other).length()
}

///|
/// Returns a vector reflected from a plane with the supplied unit normal.
pub fn Vector3::reflect(self : Vector3, normal : Vector3) -> Vector3 {
  let n = normal.normalize()
  self.subtract(n.scale(2.0 * self.dot(n))).normalize()
}

///|
/// Linearly interpolates between two vectors.
pub fn Vector3::lerp(self : Vector3, other : Vector3, t : Double) -> Vector3 {
  let f = if t < 0.0 { 0.0 } else if t > 1.0 { 1.0 } else { t }
  self.scale(1.0 - f).add(other.scale(f))
}

///|
/// Clamps each coordinate to a common absolute bound.
pub fn Vector3::clamp(self : Vector3, bound : Double) -> Vector3 {
  let limit = if bound < 0.0 { -bound } else { bound }
  let clamp_one = fn(value : Double) -> Double {
    if value < -limit {
      -limit
    } else if value > limit {
      limit
    } else {
      value
    }
  }
  { x: clamp_one(self.x), y: clamp_one(self.y), z: clamp_one(self.z) }
}

///|
/// Returns the signed direction of a z component.
pub fn Vector3::z_sign(self : Vector3) -> Int {
  if self.z > 0.0 {
    1
  } else if self.z < 0.0 {
    -1
  } else {
    0
  }
}

///|
/// Creates a direction from polar and azimuthal angles.
pub fn direction_from_angles(cos_theta : Double, phi : Double) -> Vector3 {
  let c = if cos_theta < -1.0 {
    -1.0
  } else if cos_theta > 1.0 {
    1.0
  } else {
    cos_theta
  }
  let s = (1.0 - c * c).sqrt()
  Vector3::new(s * @math.cos(phi), s * @math.sin(phi), c)
}

///|
/// Computes the cosine between two non-zero vectors.
pub fn cosine_between(first : Vector3, second : Vector3) -> Double {
  let denominator = first.length() * second.length()
  if denominator <= 0.0 {
    1.0
  } else {
    let value = first.dot(second) / denominator
    if value < -1.0 {
      -1.0
    } else if value > 1.0 {
      1.0
    } else {
      value
    }
  }
}
