// Material-composition workflows for transparent engineering studies.

///|
/// Creates a material composition with normalized mass fractions.
pub fn normalized_material_mix(
  materials : Array[Material],
  fractions : Array[Double],
  name : String,
) -> Material {
  weighted_material_mixture(materials, fractions, name)
}

///|
/// Returns the mass fraction of a material in a composition.
pub fn composition_fraction(
  material : Material,
  materials : Array[Material],
  fractions : Array[Double],
) -> Double {
  let mut total = 0.0
  let mut selected = 0.0
  let mut i = 0
  while i < materials.length() {
    let weight = if i < fractions.length() {
      fractions[i].max(0.0)
    } else {
      0.0
    }
    total = total + weight
    if materials[i].name == material.name {
      selected = selected + weight
    }
    i = i + 1
  }
  safe_ratio(selected, total)
}

///|
/// Computes a composition's effective atomic number from normalized weights.
pub fn composition_effective_z(
  materials : Array[Material],
  fractions : Array[Double],
) -> Double {
  let mut total = 0.0
  let mut weighted = 0.0
  let mut i = 0
  while i < materials.length() {
    let fraction = if i < fractions.length() {
      fractions[i].max(0.0)
    } else {
      0.0
    }
    total = total + fraction
    weighted = weighted + fraction * effective_atomic_number(materials[i])
    i = i + 1
  }
  safe_ratio(weighted, total)
}

///|
/// Computes an electron-density weighted composition index.
pub fn composition_electron_density(
  materials : Array[Material],
  fractions : Array[Double],
) -> Double {
  let mut total = 0.0
  let mut weighted = 0.0
  let mut i = 0
  while i < materials.length() {
    let fraction = if i < fractions.length() {
      fractions[i].max(0.0)
    } else {
      0.0
    }
    total = total + fraction
    weighted = weighted + fraction * relative_electron_density(materials[i])
    i = i + 1
  }
  safe_ratio(weighted, total)
}

///|
/// Computes the attenuation of a composition at a fixed energy.
pub fn composition_attenuation(
  materials : Array[Material],
  fractions : Array[Double],
  energy_mev : Double,
) -> Double {
  let mut total = 0.0
  let mut weight_total = 0.0
  let mut i = 0
  while i < materials.length() {
    let fraction = if i < fractions.length() {
      fractions[i].max(0.0)
    } else {
      0.0
    }
    total = total + fraction * materials[i].get_total_mu(energy_mev)
    weight_total = weight_total + fraction
    i = i + 1
  }
  safe_ratio(total, weight_total)
}

///|
/// Computes the attenuation curve of a composition.
pub fn composition_curve(
  materials : Array[Material],
  fractions : Array[Double],
  energies : Array[Double],
) -> Array[RegressionPoint] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    result.push(
      calibration_point(
        energies[i],
        composition_attenuation(materials, fractions, energies[i]),
        1.0,
        "composition-" + i.to_string(),
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Returns a temperature-adjusted composition.
pub fn temperature_adjusted_mix(
  materials : Array[Material],
  fractions : Array[Double],
  temperature_celsius : Double,
  reference_temperature_celsius : Double,
  expansion_coefficient : Double,
  name : String,
) -> Material {
  let adjusted = materials.map(material => {
    temperature_corrected_material(
      material, temperature_celsius, reference_temperature_celsius, expansion_coefficient,
    )
  })
  weighted_material_mixture(adjusted, fractions, name)
}

///|
/// Returns a density-adjusted composition for process control.
pub fn density_adjusted_mix(
  materials : Array[Material],
  fractions : Array[Double],
  density_scale : Double,
  name : String,
) -> Material {
  let mixed = weighted_material_mixture(materials, fractions, name)
  density_corrected_material(mixed, mixed.density * density_scale.max(0.0))
}

///|
/// Computes mass attenuation for a mixture across one energy interval.
pub fn mixture_interval_integral(
  materials : Array[Material],
  fractions : Array[Double],
  minimum_energy : Double,
  maximum_energy : Double,
  samples : Int,
) -> Double {
  let energies = uniform_grid(minimum_energy, maximum_energy, samples)
  let points = []
  let mut i = 0
  while i < energies.length() {
    points.push(
      (energies[i], composition_attenuation(materials, fractions, energies[i])),
    )
    i = i + 1
  }
  integrate_trapezoid(points)
}

///|
/// Finds the first energy at which a mixture reaches an attenuation threshold.
pub fn first_energy_above_threshold(
  materials : Array[Material],
  fractions : Array[Double],
  energies : Array[Double],
  threshold : Double,
) -> Double? {
  let mut i = 0
  while i < energies.length() {
    if composition_attenuation(materials, fractions, energies[i]) >= threshold {
      return Some(energies[i])
    }
    i = i + 1
  }
  None
}

///|
/// Computes the mixture's transmission through a common thickness.
pub fn mixture_transmission(
  materials : Array[Material],
  fractions : Array[Double],
  energy_mev : Double,
  thickness_cm : Double,
) -> Double {
  @math.exp(
    -composition_attenuation(materials, fractions, energy_mev) *
    thickness_cm.max(0.0),
  )
}

///|
/// Searches thickness for a mixture transmission target.
pub fn mixture_thickness_for_target(
  materials : Array[Material],
  fractions : Array[Double],
  energy_mev : Double,
  target : Double,
  maximum_cm : Double,
  step_cm : Double,
) -> Double {
  let target_value = design_target(target)
  let values = thickness_grid(maximum_cm, step_cm)
  let mut i = 0
  while i < values.length() {
    if mixture_transmission(materials, fractions, energy_mev, values[i]) <=
      target_value {
      return values[i]
    }
    i = i + 1
  }
  maximum_cm.max(0.0)
}

///|
/// Returns a table of component contributions to mixture attenuation.
pub fn mixture_component_table(
  materials : Array[Material],
  fractions : Array[Double],
  energy_mev : Double,
) -> Array[(String, Double)] {
  let result = []
  let mut i = 0
  while i < materials.length() {
    let fraction = if i < fractions.length() {
      fractions[i].max(0.0)
    } else {
      0.0
    }
    result.push(
      (materials[i].name, fraction * materials[i].get_total_mu(energy_mev)),
    )
    i = i + 1
  }
  result
}

///|
/// Computes a composition checksum for reproducible manifests.
pub fn composition_checksum(
  materials : Array[Material],
  fractions : Array[Double],
) -> Double {
  let mut checksum = 0.0
  let mut i = 0
  while i < materials.length() {
    let fraction = if i < fractions.length() { fractions[i] } else { 0.0 }
    checksum = checksum +
      fraction * materials[i].table_checksum() +
      (i + 1).to_double() * materials[i].density
    i = i + 1
  }
  checksum
}

///|
/// Returns a compact composition report.
pub fn composition_summary(
  materials : Array[Material],
  fractions : Array[Double],
) -> String {
  "components=" +
  materials.length().to_string() +
  ",effective_z=" +
  composition_effective_z(materials, fractions).to_string() +
  ",electron_density=" +
  composition_electron_density(materials, fractions).to_string() +
  ",checksum=" +
  composition_checksum(materials, fractions).to_string()
}
