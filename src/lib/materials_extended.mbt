// Material composition, calibration, and cross-section table utilities.

///|
/// Returns a coarse effective atomic number for built-in materials.
pub fn effective_atomic_number(material : Material) -> Double {
  match material.name {
    "Lead" => 82.0
    "Iron" => 26.0
    "Concrete" => 12.0
    "Water" => 7.4
    "Air" => 7.6
    _ => 10.0
  }
}

///|
/// Returns an approximate electron density in relative water units.
pub fn relative_electron_density(material : Material) -> Double {
  if material.density <= 0.0 {
    0.0
  } else {
    material.density * effective_atomic_number(material) / 7.4
  }
}

///|
/// Applies a density correction to all tabulated attenuation channels.
pub fn density_corrected_material(
  material : Material,
  density : Double,
) -> Material {
  let safe_density = density.max(1.0e-12)
  {
    ..material,
    density: safe_density,
    mass_atten_total: material.mass_atten_total.copy(),
    mass_photoelectric: material.mass_photoelectric.copy(),
    mass_compton: material.mass_compton.copy(),
    mass_pair_prod: material.mass_pair_prod.copy(),
  }
}

///|
/// Returns the total linear attenuation at a density-adjusted condition.
pub fn density_corrected_mu(
  material : Material,
  energy_mev : Double,
  density : Double,
) -> Double {
  material.get_total_mu(energy_mev) * density / material.density.max(1.0e-12)
}

///|
/// Returns a temperature-corrected material density using ideal expansion.
pub fn temperature_corrected_density(
  material : Material,
  temperature_celsius : Double,
  reference_temperature_celsius : Double,
  expansion_coefficient : Double,
) -> Double {
  let delta = temperature_celsius - reference_temperature_celsius
  material.density / (1.0 + expansion_coefficient.max(0.0) * delta).max(1.0e-12)
}

///|
/// Returns a material corrected for a temperature-dependent density.
pub fn temperature_corrected_material(
  material : Material,
  temperature_celsius : Double,
  reference_temperature_celsius : Double,
  expansion_coefficient : Double,
) -> Material {
  density_corrected_material(
    material,
    temperature_corrected_density(
      material, temperature_celsius, reference_temperature_celsius, expansion_coefficient,
    ),
  )
}

///|
/// Returns the mass attenuation coefficient at each energy in a grid.
pub fn mass_attenuation_table(
  material : Material,
  energies : Array[Double],
) -> Array[(Double, Double)] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    result.push((energies[i], material.mass_attenuation(energies[i])))
    i = i + 1
  }
  result
}

///|
/// Returns linear attenuation coefficients at each energy in a grid.
pub fn linear_attenuation_table(
  material : Material,
  energies : Array[Double],
) -> Array[(Double, Double)] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    result.push((energies[i], material.get_total_mu(energies[i])))
    i = i + 1
  }
  result
}

///|
/// Returns the derivative of linear attenuation by finite difference.
pub fn attenuation_derivative(
  material : Material,
  energy_mev : Double,
  relative_step : Double,
) -> Double {
  let step = energy_mev.abs().max(1.0e-6) * relative_step.abs().max(1.0e-6)
  (
    material.get_total_mu(energy_mev + step) -
    material.get_total_mu((energy_mev - step).max(1.0e-6))
  ) /
  (2.0 * step)
}

///|
/// Returns the logarithmic slope of attenuation.
pub fn attenuation_log_slope(
  material : Material,
  energy_mev : Double,
  relative_step : Double,
) -> Double {
  let mu = material.get_total_mu(energy_mev).max(1.0e-30)
  energy_mev / mu * attenuation_derivative(material, energy_mev, relative_step)
}

///|
/// Integrates a material's attenuation coefficient over an energy grid.
pub fn integrate_material_attenuation(
  material : Material,
  energies : Array[Double],
) -> Double {
  integrate_trapezoid(linear_attenuation_table(material, energies))
}

///|
/// Computes an energy-weighted material response for a source spectrum.
pub fn spectrum_material_response(
  material : Material,
  spectrum : EnergySpectrum,
  thickness_cm : Double,
) -> Double {
  let normalized = spectrum.normalize()
  let mut response = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    let line = normalized.lines[i]
    response = response +
      line.probability *
      @math.exp(-material.get_total_mu(line.energy) * thickness_cm.max(0.0))
    i = i + 1
  }
  response
}

///|
/// Computes a spectrum-weighted buildup response for one material.
pub fn spectrum_material_buildup_response(
  material : Material,
  spectrum : EnergySpectrum,
  thickness_cm : Double,
) -> Double {
  let normalized = spectrum.normalize()
  let mut response = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    let line = normalized.lines[i]
    response = response +
      line.probability *
      single_layer_buildup_transmission(material, line.energy, thickness_cm)
    i = i + 1
  }
  response
}

///|
/// Returns a mixture using explicit volume fractions.
pub fn mix_materials_by_volume(
  first : Material,
  second : Material,
  first_fraction : Double,
) -> Material {
  let fraction = clamp_probability(first_fraction)
  let second_fraction = 1.0 - fraction
  let density = fraction * first.density + second_fraction * second.density
  density_corrected_material(
    mix_materials(
      [first, second],
      [fraction, second_fraction],
      "volume-mixture",
      density,
    ),
    density,
  )
}

///|
/// Returns a weighted mixture of all materials and verifies positive weights.
pub fn weighted_material_mixture(
  materials : Array[Material],
  weights : Array[Double],
  name : String,
) -> Material {
  if materials.length() == 0 {
    return Material::air()
  }
  let safe_weights = []
  let mut total_weight = 0.0
  let mut density = 0.0
  let mut i = 0
  while i < materials.length() {
    let weight = if i < weights.length() { weights[i].max(0.0) } else { 0.0 }
    safe_weights.push(weight)
    total_weight = total_weight + weight
    density = density + weight * materials[i].density
    i = i + 1
  }
  if total_weight <= 0.0 {
    return Material::air()
  }
  let normalized = []
  i = 0
  while i < safe_weights.length() {
    normalized.push(safe_weights[i] / total_weight)
    i = i + 1
  }
  density_corrected_material(
    mix_materials(materials, normalized, name, density / total_weight),
    density / total_weight,
  )
}

///|
/// Returns a material order from lowest to highest density.
pub fn sort_materials_by_density(
  materials : Array[Material],
) -> Array[Material] {
  let remaining = materials.copy()
  let result = []
  while remaining.length() > 0 {
    let mut best = 0
    let mut value = remaining[0].density
    let mut i = 1
    while i < remaining.length() {
      if remaining[i].density < value {
        best = i
        value = remaining[i].density
      }
      i = i + 1
    }
    result.push(remaining[best])
    let _ = remaining.remove(best)
  }
  result
}

///|
/// Returns a material order from highest to lowest effective atomic number.
pub fn sort_materials_by_atomic_number(
  materials : Array[Material],
) -> Array[Material] {
  let remaining = materials.copy()
  let result = []
  while remaining.length() > 0 {
    let mut best = 0
    let mut value = effective_atomic_number(remaining[0])
    let mut i = 1
    while i < remaining.length() {
      if effective_atomic_number(remaining[i]) > value {
        best = i
        value = effective_atomic_number(remaining[i])
      }
      i = i + 1
    }
    result.push(remaining[best])
    let _ = remaining.remove(best)
  }
  result
}

///|
/// Returns an energy at which two materials have equal linear attenuation.
pub fn find_equal_attenuation_energy(
  first : Material,
  second : Material,
  minimum_energy : Double,
  maximum_energy : Double,
) -> Double {
  bisect_root(
    energy => first.get_total_mu(energy) - second.get_total_mu(energy),
    minimum_energy.max(1.0e-6),
    maximum_energy.max(minimum_energy + 1.0e-6),
    1.0e-8,
    100,
  )
}

///|
/// Returns a table of channel-specific cross sections.
pub fn material_channel_table(
  material : Material,
  energies : Array[Double],
) -> Array[(Double, CrossSectionBreakdown)] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    result.push((energies[i], material.cross_sections(energies[i])))
    i = i + 1
  }
  result
}

///|
/// Returns the fraction of total attenuation from one channel.
pub fn channel_fraction(
  material : Material,
  energy_mev : Double,
  channel : InteractionType,
) -> Double {
  let cross = material.cross_sections(energy_mev)
  match channel {
    InteractionType::Photoelectric =>
      safe_ratio(cross.photoelectric, cross.total)
    InteractionType::Compton => safe_ratio(cross.compton, cross.total)
    InteractionType::PairProduction =>
      safe_ratio(cross.pair_production, cross.total)
    _ => 0.0
  }
}

///|
/// Computes an expected interaction count through a material slab.
pub fn expected_channel_counts(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
  histories : Double,
) -> (Double, Double, Double) {
  let transmission = @math.exp(
    -material.get_total_mu(energy_mev) * thickness_cm.max(0.0),
  )
  let interactions = histories.max(0.0) * (1.0 - transmission)
  (
    interactions *
    channel_fraction(material, energy_mev, InteractionType::Photoelectric),
    interactions *
    channel_fraction(material, energy_mev, InteractionType::Compton),
    interactions *
    channel_fraction(material, energy_mev, InteractionType::PairProduction),
  )
}

///|
/// Returns a compact material physics record.
pub fn material_physics_summary(
  material : Material,
  energy_mev : Double,
) -> String {
  material.name +
  ",density=" +
  material.density.to_string() +
  ",z_eff=" +
  effective_atomic_number(material).to_string() +
  ",mu=" +
  material.get_total_mu(energy_mev).to_string() +
  ",electron_density=" +
  relative_electron_density(material).to_string()
}
