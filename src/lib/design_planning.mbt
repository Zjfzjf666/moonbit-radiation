// Deterministic design-grid helpers for engineering studies.

///|
/// Creates a non-negative thickness grid that always contains zero.
pub fn thickness_grid(maximum : Double, step : Double) -> Array[Double] {
  let limit = if maximum < 0.0 { 0.0 } else { maximum }
  let stride = if step <= 0.0 { 1.0 } else { step }
  let values = [0.0]
  let mut value = stride
  while value <= limit + 1.0e-12 {
    values.push(value)
    value = value + stride
  }
  if values[values.length() - 1] < limit - 1.0e-12 {
    values.push(limit)
  }
  values
}

///|
/// Clamps a requested transmission to the physical probability interval.
pub fn design_target(target : Double) -> Double {
  clamp_probability(target)
}

///|
/// Evaluates every thickness in a one-material design grid.
pub fn evaluate_material_grid(
  material : Material,
  energy : Double,
  target : Double,
  maximum : Double,
  step : Double,
) -> Array[ShieldingDesign] {
  let designs = []
  let target_value = design_target(target)
  let values = thickness_grid(maximum, step)
  let mut i = 0
  while i < values.length() {
    designs.push(
      evaluate_design(
        [ShieldingLayer::new(material, values[i])],
        energy,
        target_value,
      ),
    )
    i = i + 1
  }
  designs
}

///|
/// Computes the mass of a design under a rectangular beam footprint.
pub fn design_mass_grams(
  design : ShieldingDesign,
  beam_area_cm2 : Double,
) -> Double {
  if beam_area_cm2 <= 0.0 {
    return 0.0
  }
  let mut mass = 0.0
  let mut i = 0
  while i < design.layers.length() {
    mass = mass + layer_mass_grams(design.layers[i], beam_area_cm2)
    i = i + 1
  }
  mass
}

///|
/// Computes areal density for a candidate design.
pub fn design_areal_density(design : ShieldingDesign) -> Double {
  areal_density(design.layers)
}

///|
/// Returns the positive margin by which a design meets its target.
pub fn design_transmission_margin(
  design : ShieldingDesign,
  target : Double,
) -> Double {
  design_target(target) - design.transmission
}

///|
/// Returns true when a design is physically feasible for a target.
pub fn design_meets_target(design : ShieldingDesign, target : Double) -> Bool {
  design.transmission <= design_target(target)
}

///|
/// Selects the thinnest feasible design, preserving the first tie.
pub fn choose_thinnest_design(
  designs : Array[ShieldingDesign],
  target : Double,
) -> ShieldingDesign? {
  let mut best : ShieldingDesign? = None
  let mut i = 0
  while i < designs.length() {
    let candidate = designs[i]
    if design_meets_target(candidate, target) {
      match best {
        None => best = Some(candidate)
        Some(current) =>
          if candidate.total_thickness < current.total_thickness {
            best = Some(candidate)
          }
      }
    }
    i = i + 1
  }
  best
}

///|
/// Selects the lightest feasible design under a beam footprint.
pub fn choose_lightest_design(
  designs : Array[ShieldingDesign],
  target : Double,
  beam_area_cm2 : Double,
) -> ShieldingDesign? {
  let mut best : ShieldingDesign? = None
  let mut best_mass = 0.0
  let mut i = 0
  while i < designs.length() {
    let candidate = designs[i]
    if design_meets_target(candidate, target) {
      let mass = design_mass_grams(candidate, beam_area_cm2)
      match best {
        None => {
          best = Some(candidate)
          best_mass = mass
        }
        Some(_) =>
          if mass < best_mass {
            best = Some(candidate)
            best_mass = mass
          }
      }
    }
    i = i + 1
  }
  best
}

///|
/// Returns the candidate with the smallest transmission, if any exist.
pub fn choose_strongest_design(
  designs : Array[ShieldingDesign],
) -> ShieldingDesign? {
  let mut best : ShieldingDesign? = None
  let mut i = 0
  while i < designs.length() {
    let candidate = designs[i]
    match best {
      None => best = Some(candidate)
      Some(current) =>
        if candidate.transmission < current.transmission {
          best = Some(candidate)
        }
    }
    i = i + 1
  }
  best
}

///|
/// Evaluates a two-material grid in a stable row-major order.
pub fn evaluate_two_material_grid(
  first : Material,
  second : Material,
  energy : Double,
  target : Double,
  maximum_first : Double,
  maximum_second : Double,
  step : Double,
) -> Array[ShieldingDesign] {
  let designs = []
  let first_values = thickness_grid(maximum_first, step)
  let second_values = thickness_grid(maximum_second, step)
  let target_value = design_target(target)
  let mut i = 0
  while i < first_values.length() {
    let mut j = 0
    while j < second_values.length() {
      designs.push(
        evaluate_design(
          [
            ShieldingLayer::new(first, first_values[i]),
            ShieldingLayer::new(second, second_values[j]),
          ],
          energy,
          target_value,
        ),
      )
      j = j + 1
    }
    i = i + 1
  }
  designs
}

///|
/// Chooses the lightest feasible two-material grid candidate.
pub fn search_lightest_two_material_grid(
  first : Material,
  second : Material,
  energy : Double,
  target : Double,
  maximum_first : Double,
  maximum_second : Double,
  step : Double,
  beam_area_cm2 : Double,
) -> ShieldingDesign? {
  let designs = evaluate_two_material_grid(
    first, second, energy, target, maximum_first, maximum_second, step,
  )
  choose_lightest_design(designs, target, beam_area_cm2)
}

///|
/// Builds a one-layer design at the analytical optical-depth requirement.
pub fn design_at_target(
  material : Material,
  energy : Double,
  target : Double,
) -> ShieldingDesign {
  let thickness = required_material_thickness(
    material,
    energy,
    design_target(target),
  )
  evaluate_design(
    [ShieldingLayer::new(material, thickness)],
    energy,
    design_target(target),
  )
}

///|
/// Returns attenuation per unit areal density for material comparison.
pub fn attenuation_per_areal_density(
  material : Material,
  energy : Double,
) -> Double {
  if material.density <= 0.0 {
    0.0
  } else {
    material.get_total_mu(energy) / material.density
  }
}

///|
/// Returns a stable material order from highest to lowest areal efficiency.
pub fn rank_materials_by_areal_efficiency(
  materials : Array[Material],
  energy : Double,
) -> Array[Material] {
  let remaining = materials.copy()
  let ranked = []
  while remaining.length() > 0 {
    let mut best_index = 0
    let mut best_value = attenuation_per_areal_density(remaining[0], energy)
    let mut i = 1
    while i < remaining.length() {
      let value = attenuation_per_areal_density(remaining[i], energy)
      if value > best_value {
        best_index = i
        best_value = value
      }
      i = i + 1
    }
    ranked.push(remaining[best_index])
    let _ = remaining.remove(best_index)
  }
  ranked
}

///|
/// Evaluates one fixed material across an energy grid.
pub fn material_energy_designs(
  material : Material,
  energies : Array[Double],
  thickness : Double,
  target : Double,
) -> Array[ShieldingDesign] {
  let designs = []
  let mut i = 0
  while i < energies.length() {
    designs.push(
      evaluate_design(
        [ShieldingLayer::new(material, thickness)],
        energies[i],
        design_target(target),
      ),
    )
    i = i + 1
  }
  designs
}

///|
/// Returns the fraction of a design target that remains after attenuation.
pub fn residual_target_fraction(
  design : ShieldingDesign,
  target : Double,
) -> Double {
  let target_value = design_target(target)
  if target_value <= 0.0 {
    0.0
  } else {
    design.transmission / target_value
  }
}
