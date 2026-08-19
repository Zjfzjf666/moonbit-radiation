// Complementary analytical shielding models for engineering workflows.

///|
/// Returns the physical path through a slab at an incidence cosine.
pub fn oblique_slab_path(
  thickness : Double,
  direction_cosine : Double,
) -> Double {
  if thickness <= 0.0 {
    return 0.0
  }
  let cosine = direction_cosine.abs()
  if cosine <= 1.0e-12 {
    0.0
  } else {
    thickness / cosine
  }
}

///|
/// Computes the inverse-square fluence from a point source.
pub fn inverse_square_fluence(
  source_strength : Double,
  distance_cm : Double,
) -> Double {
  if source_strength <= 0.0 || distance_cm <= 0.0 {
    0.0
  } else {
    source_strength / (4.0 * 3.141592653589793 * distance_cm * distance_cm)
  }
}

///|
/// Computes point-source fluence after a homogeneous shield.
pub fn point_source_shielded_fluence(
  source_strength : Double,
  distance_cm : Double,
  material : Material,
  energy : Double,
  thickness : Double,
) -> Double {
  inverse_square_fluence(source_strength, distance_cm) *
  @math.exp(-material.get_total_mu(energy) * thickness)
}

///|
/// Computes transmission along an oblique path in an assembly.
pub fn oblique_stack_transmission(
  layers : Array[ShieldingLayer],
  energy : Double,
  direction_cosine : Double,
) -> Double {
  let cosine = direction_cosine.abs()
  if cosine <= 1.0e-12 {
    return 0.0
  }
  let mut optical = 0.0
  let mut i = 0
  while i < layers.length() {
    optical = optical +
      layers[i].material.get_total_mu(energy) *
      oblique_slab_path(layers[i].thickness, cosine)
    i = i + 1
  }
  @math.exp(-optical)
}

///|
/// Returns the thickness at which a material reaches a target transmission.
pub fn thickness_at_target(
  material : Material,
  energy : Double,
  target : Double,
) -> Double {
  required_material_thickness(material, energy, target)
}

///|
/// Returns the half-value thickness for an oblique ray.
pub fn oblique_half_value_layer(
  material : Material,
  energy : Double,
  direction_cosine : Double,
) -> Double {
  let cosine = direction_cosine.abs()
  if cosine <= 1.0e-12 {
    0.0
  } else {
    half_value_layer(material.get_total_mu(energy)) * cosine
  }
}

///|
/// Computes the transmission corresponding to a number of HVLs.
pub fn transmission_from_hvls(number_of_hvls : Double) -> Double {
  if number_of_hvls <= 0.0 {
    1.0
  } else {
    @math.exp(-0.6931471805599453 * number_of_hvls)
  }
}

///|
/// Computes an equivalent number of HVLs from a transmission ratio.
pub fn hvls_from_transmission(transmission : Double) -> Double {
  if transmission <= 0.0 {
    0.0
  } else {
    -@math.ln(transmission) / @math.ln(2.0)
  }
}

///|
/// Computes cumulative narrow-beam transmission after every layer.
pub fn cumulative_transmission(
  layers : Array[ShieldingLayer],
  energy : Double,
) -> Array[Double] {
  let result = []
  let mut value = 1.0
  let mut i = 0
  while i < layers.length() {
    value = value *
      @math.exp(-layers[i].material.get_total_mu(energy) * layers[i].thickness)
    result.push(value)
    i = i + 1
  }
  result
}

///|
/// Computes optical depths for each individual layer.
pub fn layer_optical_depths(
  layers : Array[ShieldingLayer],
  energy : Double,
) -> Array[Double] {
  let result = []
  let mut i = 0
  while i < layers.length() {
    result.push(layers[i].material.get_total_mu(energy) * layers[i].thickness)
    i = i + 1
  }
  result
}

///|
/// Integrates the exponential attenuation over a finite source energy window.
pub fn integrate_transmission_over_energy(
  material : Material,
  interval : EnergyInterval,
  thickness : Double,
  samples : Int,
) -> Double {
  let count = if samples < 2 { 2 } else { samples }
  let lo = if interval.lower > 0.0 { interval.lower } else { 1.0e-3 }
  let hi = if interval.upper > lo { interval.upper } else { lo }
  let step = (hi - lo) / (count - 1).to_double()
  let mut sum = 0.0
  let mut i = 0
  while i < count {
    let energy = lo + i.to_double() * step
    let weight = if i == 0 || i == count - 1 { 0.5 } else { 1.0 }
    sum = sum + weight * @math.exp(-material.get_total_mu(energy) * thickness)
    i = i + 1
  }
  sum * step
}

///|
/// Evaluates a geometric buildup approximation for repeated scattering orders.
pub fn geometric_buildup(
  single_scatter_probability : Double,
  orders : Int,
) -> Double {
  if orders <= 0 {
    return 1.0
  }
  let probability = if single_scatter_probability < 0.0 {
    0.0
  } else if single_scatter_probability > 0.999999 {
    0.999999
  } else {
    single_scatter_probability
  }
  let mut value = 1.0
  let mut term = 1.0
  let mut i = 0
  while i < orders {
    term = term * probability
    value = value + term
    i = i + 1
  }
  value
}

///|
/// Computes a simple buildup-corrected transmission for one layer.
pub fn single_layer_buildup_transmission(
  material : Material,
  energy : Double,
  thickness : Double,
) -> Double {
  let mu_x = material.get_total_mu(energy) * thickness
  buildup_factor_taylor(energy, mu_x, material.name) * @math.exp(-mu_x)
}

///|
/// Computes the ratio between buildup and narrow-beam estimates.
pub fn buildup_multiplier(
  material : Material,
  energy : Double,
  thickness : Double,
) -> Double {
  let narrow = @math.exp(-material.get_total_mu(energy) * thickness)
  let corrected = single_layer_buildup_transmission(material, energy, thickness)
  if narrow <= 0.0 {
    0.0
  } else {
    corrected / narrow
  }
}

///|
/// Converts a dose rate at one distance to another distance.
pub fn inverse_square_scale(
  rate : Double,
  old_distance_cm : Double,
  new_distance_cm : Double,
) -> Double {
  if old_distance_cm <= 0.0 || new_distance_cm <= 0.0 {
    0.0
  } else {
    rate *
    old_distance_cm *
    old_distance_cm /
    (new_distance_cm * new_distance_cm)
  }
}

///|
/// Computes the total areal attenuation coefficient of a stack.
pub fn areal_attenuation_coefficient(
  layers : Array[ShieldingLayer],
  energy : Double,
) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < layers.length() {
    total = total +
      layers[i].material.get_total_mu(energy) * layers[i].thickness
    i = i + 1
  }
  total
}
