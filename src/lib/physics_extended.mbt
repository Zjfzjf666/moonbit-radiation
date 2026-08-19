// Extended photon-interaction and secondary-energy approximations.

///|
/// Returns a smooth Rayleigh-like scattering fraction below one MeV.
pub fn rayleigh_fraction(material : Material, energy_mev : Double) -> Double {
  let energy = energy_mev.max(1.0e-6)
  let z = effective_atomic_number(material)
  clamp_probability(0.012 * z * z / (energy * energy + 0.012 * z * z))
}

///|
/// Returns an approximate photoelectric edge energy for a material.
pub fn photoelectric_edge(material : Material) -> Double {
  match material.name {
    "Lead" => 0.088
    "Iron" => 0.0071
    "Concrete" => 0.008
    "Water" => 0.00054
    "Air" => 0.00054
    _ => 0.001
  }
}

///|
/// Returns a smooth pair-production onset factor.
pub fn pair_production_factor(
  material : Material,
  energy_mev : Double,
) -> Double {
  let threshold = 1.022
  if energy_mev <= threshold {
    0.0
  } else {
    let excess = (energy_mev - threshold) / energy_mev
    clamp_probability(
      excess * (effective_atomic_number(material) / 82.0).sqrt(),
    )
  }
}

///|
/// Returns a normalized approximate channel probability including Rayleigh scattering.
pub fn extended_channel_probabilities(
  material : Material,
  energy_mev : Double,
) -> (Double, Double, Double, Double) {
  let cross = material.cross_sections(energy_mev)
  let rayleigh = rayleigh_fraction(material, energy_mev)
  let pair = cross.pair_production *
    (1.0 + pair_production_factor(material, energy_mev))
  let total = cross.photoelectric + cross.compton + pair + rayleigh
  if total <= 0.0 {
    (0.0, 0.0, 0.0, 0.0)
  } else {
    (
      cross.photoelectric / total,
      cross.compton / total,
      pair / total,
      rayleigh / total,
    )
  }
}

///|
/// Returns the Klein-Nishina differential weight for a cosine angle.
pub fn klein_nishina_differential(
  energy_mev : Double,
  cos_theta : Double,
) -> Double {
  let alpha = energy_mev.max(0.0) / electron_rest_energy_mev
  let cosine = clamp_double(cos_theta, -1.0, 1.0)
  let scattered_ratio = 1.0 / (1.0 + alpha * (1.0 - cosine))
  let sine_squared = 1.0 - cosine * cosine
  scattered_ratio *
  scattered_ratio *
  (scattered_ratio + 1.0 / scattered_ratio - sine_squared)
}

///|
/// Integrates an angular differential weight over a cosine grid.
pub fn integrate_klein_nishina(energy_mev : Double, samples : Int) -> Double {
  let count = samples.max(2)
  let cosines = uniform_grid(-1.0, 1.0, count)
  let values = []
  let mut i = 0
  while i < cosines.length() {
    values.push(klein_nishina_differential(energy_mev, cosines[i]))
    i = i + 1
  }
  integrate_simpson(-1.0, 1.0, values)
}

///|
/// Returns the maximum Compton recoil energy.
pub fn maximum_compton_recoil(energy_mev : Double) -> Double {
  energy_mev.max(0.0) *
  (1.0 - 1.0 / (1.0 + 2.0 * energy_mev.max(0.0) / electron_rest_energy_mev))
}

///|
/// Returns the Compton electron energy for a cosine scattering angle.
pub fn compton_electron_energy(
  energy_mev : Double,
  cos_theta : Double,
) -> Double {
  (energy_mev - compton_scattered_energy(energy_mev, cos_theta)).max(0.0)
}

///|
/// Returns the recoil electron direction in a local basis.
pub fn recoil_direction(cos_theta : Double, phi : Double) -> Vector3 {
  let cosine = clamp_double(cos_theta, -1.0, 1.0)
  let sine = (1.0 - cosine * cosine).max(0.0).sqrt()
  Vector3::new(sine * @math.cos(phi), sine * @math.sin(phi), cosine)
}

///|
/// Samples a Compton cosine using a bounded rejection loop.
pub fn sample_compton_cosine(energy_mev : Double, prng : PRNG) -> Double {
  let mut accepted = false
  let mut cosine = 1.0
  let mut i = 0
  while i < 100 && !accepted {
    let candidate = prng.next_double() * 2.0 - 1.0
    let weight = klein_nishina_differential(energy_mev, candidate)
    let envelope = klein_nishina_differential(energy_mev, 1.0).max(
      klein_nishina_differential(energy_mev, -1.0),
    )
    if envelope <= 0.0 || prng.next_double() * envelope <= weight {
      cosine = candidate
      accepted = true
    }
    i = i + 1
  }
  cosine
}

///|
/// Returns the kinetic energy split between pair-production secondaries.
pub fn pair_secondary_energies(
  energy_mev : Double,
  asymmetry : Double,
) -> (Double, Double) {
  let kinetic = (energy_mev - 2.0 * electron_rest_energy_mev).max(0.0)
  let fraction = clamp_double(0.5 + 0.5 * asymmetry, 0.0, 1.0)
  (
    electron_rest_energy_mev + kinetic * fraction,
    electron_rest_energy_mev + kinetic * (1.0 - fraction),
  )
}

///|
/// Returns the energy deposited by positron annihilation photons.
pub fn annihilation_energy(positron_energy_mev : Double) -> Double {
  (positron_energy_mev.max(0.0) + electron_rest_energy_mev) * 2.0
}

///|
/// Returns an approximate collisional stopping power in MeV/cm.
pub fn electron_stopping_power(
  material : Material,
  electron_energy_mev : Double,
) -> Double {
  if electron_energy_mev <= 0.0 || material.density <= 0.0 {
    0.0
  } else {
    0.02 *
    material.density *
    effective_atomic_number(material).sqrt() *
    (1.0 + 0.25 * @math.ln(1.0 + electron_energy_mev)) /
    electron_energy_mev.sqrt()
  }
}

///|
/// Estimates the continuous-slowing-down electron range.
pub fn electron_range_cm(
  material : Material,
  electron_energy_mev : Double,
) -> Double {
  if electron_energy_mev <= 0.0 {
    0.0
  } else {
    let stopping = electron_stopping_power(material, electron_energy_mev)
    if stopping <= 0.0 {
      0.0
    } else {
      electron_energy_mev / stopping
    }
  }
}

///|
/// Estimates a material radiation length in centimetres.
pub fn radiation_length_cm(material : Material) -> Double {
  if material.density <= 0.0 {
    0.0
  } else {
    let z = effective_atomic_number(material).max(1.0)
    716.4 * material.density / (z * (z + 1.0) * @math.ln(287.0 / z.sqrt()))
  }
}

///|
/// Estimates the fraction of energy lost to radiative bremsstrahlung.
pub fn bremsstrahlung_fraction(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
) -> Double {
  let length = radiation_length_cm(material)
  if length <= 0.0 {
    0.0
  } else {
    clamp_probability(
      1.0 -
      @math.exp(-thickness_cm.max(0.0) / length) *
      @math.exp(-energy_mev.max(0.0) / 20.0),
    )
  }
}

///|
/// Returns the mean deposited energy of one photon in a slab.
pub fn mean_deposited_energy(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
) -> Double {
  let transmission = @math.exp(
    -material.get_total_mu(energy_mev) * thickness_cm.max(0.0),
  )
  energy_mev.max(0.0) * (1.0 - transmission)
}

///|
/// Returns deposited energy for a multilayer stack per incident photon.
pub fn multilayer_deposited_energy(
  layers : Array[ShieldingLayer],
  energy_mev : Double,
) -> Double {
  let mut remaining = energy_mev.max(0.0)
  let mut deposited = 0.0
  let mut i = 0
  while i < layers.length() {
    let layer_deposit = mean_deposited_energy(
      layers[i].material,
      remaining,
      layers[i].thickness,
    )
    deposited = deposited + layer_deposit
    remaining = (remaining - layer_deposit).max(0.0)
    i = i + 1
  }
  deposited
}

///|
/// Returns a depth-dependent analytical energy deposition profile.
pub fn multilayer_deposition_profile(
  layers : Array[ShieldingLayer],
  energy_mev : Double,
) -> Array[(Double, Double)] {
  let result = []
  let mut depth = 0.0
  let mut remaining = energy_mev.max(0.0)
  let mut i = 0
  while i < layers.length() {
    let layer = layers[i]
    let midpoint = depth + layer.thickness * 0.5
    let deposit = mean_deposited_energy(
      layer.material,
      remaining,
      layer.thickness,
    )
    result.push((midpoint, deposit))
    remaining = (remaining - deposit).max(0.0)
    depth = depth + layer.thickness
    i = i + 1
  }
  result
}

///|
/// Computes an energy-weighted deposited-energy spectrum.
pub fn spectrum_deposited_energy(
  spectrum : EnergySpectrum,
  layers : Array[ShieldingLayer],
) -> Double {
  let normalized = spectrum.normalize()
  let mut total = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    total = total +
      normalized.lines[i].probability *
      multilayer_deposited_energy(layers, normalized.lines[i].energy)
    i = i + 1
  }
  total
}

///|
/// Applies a single-scatter buildup approximation to a transmission.
pub fn scatter_buildup_correction(
  transmission : Double,
  optical_depth : Double,
  scatter_fraction : Double,
) -> Double {
  let depth = optical_depth.max(0.0)
  let fraction = clamp_probability(scatter_fraction)
  clamp_probability(
    transmission.max(0.0) *
    (1.0 + fraction * depth + 0.5 * fraction * fraction * depth * depth),
  )
}

///|
/// Computes a buildup-corrected response for a spectrum and layer stack.
pub fn extended_spectrum_transmission(
  spectrum : EnergySpectrum,
  layers : Array[ShieldingLayer],
  scatter_fraction : Double,
) -> Double {
  let normalized = spectrum.normalize()
  let stack = LayerStack::from_layers(layers)
  let mut total = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    let energy = normalized.lines[i].energy
    let narrow = stack.analytic_transmission(energy)
    let corrected = scatter_buildup_correction(
      narrow,
      stack.optical_depth(energy),
      scatter_fraction,
    )
    total = total + normalized.lines[i].probability * corrected
    i = i + 1
  }
  clamp_probability(total)
}

///|
/// Returns an equivalent optical depth from a measured transmission.
pub fn optical_depth_from_transmission(transmission : Double) -> Double {
  required_optical_depth(clamp_probability(transmission))
}

///|
/// Returns a material thickness from a measured transmission.
pub fn thickness_from_measured_transmission(
  material : Material,
  energy_mev : Double,
  transmission : Double,
) -> Double {
  required_material_thickness(
    material,
    energy_mev,
    clamp_probability(transmission),
  )
}

///|
/// Returns an energy-dependent attenuation length.
pub fn attenuation_length_cm(
  material : Material,
  energy_mev : Double,
) -> Double {
  let mu = material.get_total_mu(energy_mev)
  if mu <= 0.0 {
    1.0e300
  } else {
    1.0 / mu
  }
}

///|
/// Returns the number of attenuation lengths in a layer.
pub fn attenuation_lengths(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
) -> Double {
  thickness_cm.max(0.0) / attenuation_length_cm(material, energy_mev)
}

///|
/// Returns a compact extended-physics summary.
pub fn extended_physics_summary(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
) -> String {
  material.name +
  ",energy=" +
  energy_mev.to_string() +
  ",rayleigh=" +
  rayleigh_fraction(material, energy_mev).to_string() +
  ",pair_factor=" +
  pair_production_factor(material, energy_mev).to_string() +
  ",range_cm=" +
  electron_range_cm(material, energy_mev).to_string() +
  ",attenuation_lengths=" +
  attenuation_lengths(material, energy_mev, thickness_cm).to_string()
}
