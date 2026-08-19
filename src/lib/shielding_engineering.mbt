// Engineering margin, tolerance, and multi-layer shielding utilities.

///|
/// Computes total optical depth for an assembly at one energy.
pub fn stack_optical_depth(
  layers : Array[ShieldingLayer],
  energy_mev : Double,
) -> Double {
  array_sum(layer_optical_depths(layers, energy_mev))
}

///|
/// Computes a transmission value after applying an incidence-angle correction.
pub fn angle_corrected_stack_transmission(
  layers : Array[ShieldingLayer],
  energy_mev : Double,
  cosine : Double,
) -> Double {
  oblique_stack_transmission(layers, energy_mev, cosine)
}

///|
/// Returns an effective half-value layer for a multi-material stack.
pub fn effective_stack_hvl(
  layers : Array[ShieldingLayer],
  energy_mev : Double,
) -> Double {
  let optical = stack_optical_depth(layers, energy_mev)
  if optical <= 0.0 {
    0.0
  } else {
    array_sum(layers.map(layer => layer.thickness)) * @math.ln(2.0) / optical
  }
}

///|
/// Computes the thickness margin against a maximum design limit.
pub fn thickness_margin(
  design : ShieldingDesign,
  maximum_cm : Double,
) -> Double {
  maximum_cm.max(0.0) - design.total_thickness
}

///|
/// Computes a mass margin against an equipment limit.
pub fn mass_margin(
  design : ShieldingDesign,
  beam_area_cm2 : Double,
  maximum_grams : Double,
) -> Double {
  maximum_grams.max(0.0) - design_mass_grams(design, beam_area_cm2)
}

///|
/// Computes a transmission margin in log space for robust comparison.
pub fn log_transmission_margin(
  design : ShieldingDesign,
  target : Double,
) -> Double {
  let observed = design.transmission.max(1.0e-300)
  let required = design_target(target).max(1.0e-300)
  @math.ln(required) - @math.ln(observed)
}

///|
/// Returns a design with thicknesses expanded by a manufacturing tolerance.
pub fn expand_design_tolerance(
  design : ShieldingDesign,
  relative_tolerance : Double,
  energy_mev : Double,
) -> ShieldingDesign {
  let factor = 1.0 + relative_tolerance.abs()
  let layers = design.layers.map(layer => {
    ..layer,
    thickness: layer.thickness.max(0.0) * factor,
  })
  evaluate_design(layers, energy_mev, design.transmission)
}

///|
/// Returns a design with thicknesses reduced by a manufacturing tolerance.
pub fn reduce_design_tolerance(
  design : ShieldingDesign,
  relative_tolerance : Double,
  energy_mev : Double,
) -> ShieldingDesign {
  let factor = (1.0 - relative_tolerance.abs()).max(0.0)
  let layers = design.layers.map(layer => {
    ..layer,
    thickness: layer.thickness.max(0.0) * factor,
  })
  evaluate_design(layers, energy_mev, design.transmission)
}

///|
/// Computes the worst transmission across sampled energies.
pub fn worst_case_transmission(
  layers : Array[ShieldingLayer],
  energies : Array[Double],
) -> Double {
  if energies.length() == 0 {
    return 1.0
  }
  let mut worst = 0.0
  let mut i = 0
  while i < energies.length() {
    let value = LayerStack::from_layers(layers).analytic_transmission(
      energies[i],
    )
    if value > worst {
      worst = value
    }
    i = i + 1
  }
  worst
}

///|
/// Computes the best transmission across sampled energies.
pub fn best_case_transmission(
  layers : Array[ShieldingLayer],
  energies : Array[Double],
) -> Double {
  if energies.length() == 0 {
    return 1.0
  }
  let mut best = 1.0
  let mut i = 0
  while i < energies.length() {
    let value = LayerStack::from_layers(layers).analytic_transmission(
      energies[i],
    )
    if value < best {
      best = value
    }
    i = i + 1
  }
  best
}

///|
/// Returns the energy at which a stack has the highest sampled leakage.
pub fn worst_case_energy(
  layers : Array[ShieldingLayer],
  energies : Array[Double],
) -> Double {
  if energies.length() == 0 {
    return 0.0
  }
  let mut selected = energies[0]
  let mut maximum = LayerStack::from_layers(layers).analytic_transmission(
    selected,
  )
  let mut i = 1
  while i < energies.length() {
    let value = LayerStack::from_layers(layers).analytic_transmission(
      energies[i],
    )
    if value > maximum {
      maximum = value
      selected = energies[i]
    }
    i = i + 1
  }
  selected
}

///|
/// Builds a transmission envelope across a finite energy grid.
pub fn transmission_envelope(
  layers : Array[ShieldingLayer],
  energies : Array[Double],
) -> Array[RegressionPoint] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    result.push(
      calibration_point(
        energies[i],
        LayerStack::from_layers(layers).analytic_transmission(energies[i]),
        1.0,
        "energy-" + i.to_string(),
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Computes an energy-weighted leakage objective for a design.
pub fn weighted_leakage_objective(
  layers : Array[ShieldingLayer],
  energies : Array[Double],
  weights : Array[Double],
) -> Double {
  if energies.length() == 0 {
    return 0.0
  }
  let mut total = 0.0
  let mut weight_total = 0.0
  let mut i = 0
  while i < energies.length() {
    let weight = if i < weights.length() { weights[i].max(0.0) } else { 1.0 }
    total = total +
      weight *
      LayerStack::from_layers(layers).analytic_transmission(energies[i])
    weight_total = weight_total + weight
    i = i + 1
  }
  safe_ratio(total, weight_total)
}

///|
/// Computes an areal-density balance between adjacent layers.
pub fn layer_balance_index(layers : Array[ShieldingLayer]) -> Double {
  if layers.length() < 2 {
    return 0.0
  }
  let densities = layers.map(layer => layer.material.density * layer.thickness)
  let average = array_mean(densities)
  if average <= 0.0 {
    0.0
  } else {
    array_rms(densities.map(value => value - average)) / average
  }
}

///|
/// Reorders layers from low attenuation to high attenuation at an energy.
pub fn order_layers_by_attenuation(
  layers : Array[ShieldingLayer],
  energy_mev : Double,
) -> Array[ShieldingLayer] {
  let remaining = layers.copy()
  let result = []
  while remaining.length() > 0 {
    let mut best = 0
    let mut value = remaining[0].material.get_total_mu(energy_mev)
    let mut i = 1
    while i < remaining.length() {
      let candidate = remaining[i].material.get_total_mu(energy_mev)
      if candidate < value {
        best = i
        value = candidate
      }
      i = i + 1
    }
    result.push(remaining[best])
    let _ = remaining.remove(best)
  }
  result
}

///|
/// Evaluates whether all sampled energy points meet a target.
pub fn meets_energy_envelope(
  layers : Array[ShieldingLayer],
  energies : Array[Double],
  target : Double,
) -> Bool {
  let required = design_target(target)
  let mut valid = true
  let mut i = 0
  while i < energies.length() && valid {
    valid = LayerStack::from_layers(layers).analytic_transmission(energies[i]) <=
      required
    i = i + 1
  }
  valid
}

///|
/// Returns a safe thickness range from a nominal and relative tolerance.
pub fn design_tolerance_range(
  design : ShieldingDesign,
  relative_tolerance : Double,
) -> (Double, Double) {
  thickness_uncertainty_interval(
    design.total_thickness,
    relative_tolerance,
    1.0,
  )
}

///|
/// Computes an engineering score including target and margin penalties.
pub fn robust_design_score(
  design : ShieldingDesign,
  target : Double,
  maximum_thickness : Double,
  beam_area_cm2 : Double,
  weights : (Double, Double, Double),
) -> Double {
  let leakage = (design.transmission - design_target(target)).max(0.0)
  let thickness_excess = (design.total_thickness - maximum_thickness).max(0.0)
  weighted_design_score(
    design.total_thickness,
    design_mass_grams(design, beam_area_cm2),
    0.0,
    weights,
  ) +
  leakage * 1.0e6 +
  thickness_excess * 1.0e6
}

///|
/// Produces a compact engineering design summary.
pub fn engineering_design_summary(
  design : ShieldingDesign,
  beam_area_cm2 : Double,
) -> String {
  "layers=" +
  design.layers.length().to_string() +
  ",thickness_cm=" +
  design.total_thickness.to_string() +
  ",mass_g=" +
  design_mass_grams(design, beam_area_cm2).to_string() +
  ",optical_depth=" +
  design.optical_depth.to_string() +
  ",transmission=" +
  design.transmission.to_string() +
  ",meets_target=" +
  design.meets_target.to_string()
}
