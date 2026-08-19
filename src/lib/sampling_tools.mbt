// Reproducible sampling helpers for sources and uncertainty studies.

///|
/// Samples a unit vector uniformly on the sphere.
pub fn sample_isotropic_direction(prng : PRNG) -> Vector3 {
  let cosine = 1.0 - 2.0 * prng.next_double()
  let phi = 2.0 * 3.141592653589793 * prng.next_double()
  direction_from_angles(cosine, phi)
}

///|
/// Samples a direction uniformly inside a cone around an axis.
pub fn sample_cone_direction(
  axis : Vector3,
  half_angle : Double,
  prng : PRNG,
) -> Vector3 {
  let angle = if half_angle < 0.0 {
    0.0
  } else if half_angle > 3.141592653589793 {
    3.141592653589793
  } else {
    half_angle
  }
  let cosine = 1.0 - prng.next_double() * (1.0 - @math.cos(angle))
  let phi = 2.0 * 3.141592653589793 * prng.next_double()
  rotate_direction(axis.normalize(), cosine, phi)
}

///|
/// Samples a point uniformly from a rectangle centered at the origin.
pub fn sample_rectangle(
  half_width : Double,
  half_height : Double,
  prng : PRNG,
) -> Vector3 {
  let width = if half_width < 0.0 { -half_width } else { half_width }
  let height = if half_height < 0.0 { -half_height } else { half_height }
  Vector3::new(
    (2.0 * prng.next_double() - 1.0) * width,
    (2.0 * prng.next_double() - 1.0) * height,
    0.0,
  )
}

///|
/// Samples a point uniformly from a disk using polar area coordinates.
pub fn sample_disk(radius : Double, prng : PRNG) -> Vector3 {
  let r = if radius < 0.0 { -radius } else { radius }
  let radial = r * prng.next_double().sqrt()
  let phi = 2.0 * 3.141592653589793 * prng.next_double()
  Vector3::new(radial * @math.cos(phi), radial * @math.sin(phi), 0.0)
}

///|
/// Samples a normal variate using the Box-Muller transform.
pub fn sample_normal(
  prng : PRNG,
  mean : Double,
  standard_deviation : Double,
) -> Double {
  let raw_first = prng.next_double()
  let first = if raw_first <= 1.0e-15 { 1.0e-15 } else { raw_first }
  let second = prng.next_double()
  let normal = (-2.0 * @math.ln(first)).sqrt() *
    @math.cos(2.0 * 3.141592653589793 * second)
  let deviation = if standard_deviation < 0.0 {
    0.0
  } else {
    standard_deviation
  }
  mean + normal * deviation
}

///|
/// Samples an exponential variate with a positive rate.
pub fn sample_exponential(prng : PRNG, rate : Double) -> Double {
  if rate <= 0.0 {
    0.0
  } else {
    sample_free_path(rate, prng.next_double())
  }
}

///|
/// Returns one reproducible stratified sample in stratum `index`.
pub fn stratified_sample(index : Int, strata : Int, prng : PRNG) -> Double {
  if strata <= 0 || index < 0 || index >= strata {
    0.0
  } else {
    (index.to_double() + prng.next_double()) / strata.to_double()
  }
}

///|
/// Returns a van der Corput base-two sample for deterministic integration.
pub fn van_der_corput(index : Int) -> Double {
  if index < 0 {
    0.0
  } else {
    let mut value = index + 1
    let mut denominator = 1.0
    let mut result = 0.0
    while value > 0 {
      denominator = denominator * 2.0
      result = result + (value % 2).to_double() / denominator
      value = value / 2
    }
    result
  }
}

///|
/// Creates a deterministic low-discrepancy energy sample grid.
pub fn low_discrepancy_energies(
  minimum : Double,
  maximum : Double,
  samples : Int,
) -> Array[Double] {
  let count = if samples <= 0 { 0 } else { samples }
  let lo = if minimum > 0.0 { minimum } else { 1.0e-3 }
  let hi = if maximum > lo { maximum } else { lo }
  let result = []
  let mut i = 0
  while i < count {
    let fraction = van_der_corput(i)
    result.push(lo * (1.0 - fraction) + hi * fraction)
    i = i + 1
  }
  result
}

///|
/// Samples an interaction channel from a material's explicit coefficients.
pub fn sample_interaction(
  material : Material,
  energy : Double,
  prng : PRNG,
) -> InteractionType {
  let cross = material.cross_sections(energy)
  let total = cross.modelled_total()
  if total <= 0.0 {
    InteractionType::Photoelectric
  } else {
    let sample = prng.next_double() * total
    if sample < cross.photoelectric {
      InteractionType::Photoelectric
    } else if sample < cross.photoelectric + cross.compton {
      InteractionType::Compton
    } else {
      InteractionType::PairProduction
    }
  }
}
