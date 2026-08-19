// Local sensitivity and uncertainty propagation for shielding studies.

///|
fn replace_layer_thickness(
  layers : Array[ShieldingLayer],
  index : Int,
  thickness : Double,
) -> Array[ShieldingLayer] {
  let result = []
  let mut i = 0
  while i < layers.length() {
    let value = if i == index { thickness } else { layers[i].thickness }
    result.push(ShieldingLayer::new(layers[i].material, value))
    i = i + 1
  }
  result
}

///|
fn replace_layer_material(
  layers : Array[ShieldingLayer],
  index : Int,
  material : Material,
) -> Array[ShieldingLayer] {
  let result = []
  let mut i = 0
  while i < layers.length() {
    let value = if i == index { material } else { layers[i].material }
    result.push(ShieldingLayer::new(value, layers[i].thickness))
    i = i + 1
  }
  result
}

///|
/// Calculates transmission sensitivity to one layer thickness.
pub fn thickness_sensitivity(
  layers : Array[ShieldingLayer],
  energy : Double,
  index : Int,
  delta : Double,
) -> SensitivityPoint {
  let baseline = LayerStack::from_layers(layers).analytic_transmission(energy)
  let original = match layers.get(index) {
    Some(layer) => layer.thickness
    None => 0.0
  }
  let perturbation = if delta.abs() <= 1.0e-12 { 1.0e-3 } else { delta }
  let perturbed_layers = replace_layer_thickness(
    layers,
    index,
    if original + perturbation < 0.0 {
      0.0
    } else {
      original + perturbation
    },
  )
  let response = LayerStack::from_layers(perturbed_layers).analytic_transmission(
    energy,
  )
  {
    parameter: "layer_" + index.to_string() + "_thickness_cm",
    baseline: original,
    perturbed: original + perturbation,
    response_baseline: baseline,
    response_perturbed: response,
    derivative: finite_difference(original, perturbation, baseline, response),
    relative_sensitivity: relative_finite_difference(
      original, perturbation, baseline, response,
    ),
  }
}

///|
/// Calculates transmission sensitivity to source energy.
pub fn energy_sensitivity(
  layers : Array[ShieldingLayer],
  energy : Double,
  delta : Double,
) -> SensitivityPoint {
  let baseline = LayerStack::from_layers(layers).analytic_transmission(energy)
  let perturbation = if delta.abs() <= 1.0e-12 { energy * 0.01 } else { delta }
  let perturbed_energy = if energy + perturbation <= 0.0 {
    energy * 0.5
  } else {
    energy + perturbation
  }
  let response = LayerStack::from_layers(layers).analytic_transmission(
    perturbed_energy,
  )
  {
    parameter: "source_energy_mev",
    baseline: energy,
    perturbed: perturbed_energy,
    response_baseline: baseline,
    response_perturbed: response,
    derivative: finite_difference(
      energy,
      perturbed_energy - energy,
      baseline,
      response,
    ),
    relative_sensitivity: relative_finite_difference(
      energy,
      perturbed_energy - energy,
      baseline,
      response,
    ),
  }
}

///|
/// Calculates sensitivity to replacing one layer with another material.
pub fn material_sensitivity(
  layers : Array[ShieldingLayer],
  energy : Double,
  index : Int,
  replacement : Material,
) -> SensitivityPoint {
  let baseline = LayerStack::from_layers(layers).analytic_transmission(energy)
  let original = match layers.get(index) {
    Some(layer) => layer.material.get_total_mu(energy)
    None => 0.0
  }
  let changed = replace_layer_material(layers, index, replacement)
  let response = LayerStack::from_layers(changed).analytic_transmission(energy)
  {
    parameter: "layer_" + index.to_string() + "_material_mu",
    baseline: original,
    perturbed: replacement.get_total_mu(energy),
    response_baseline: baseline,
    response_perturbed: response,
    derivative: response - baseline,
    relative_sensitivity: if baseline.abs() <= 1.0e-30 {
      0.0
    } else {
      (response - baseline) / baseline
    },
  }
}

///|
/// Builds a report for all layer thicknesses.
pub fn thickness_sensitivity_report(
  layers : Array[ShieldingLayer],
  energy : Double,
  delta : Double,
) -> SensitivityReport {
  let points = []
  let baseline = LayerStack::from_layers(layers).analytic_transmission(energy)
  let mut i = 0
  while i < layers.length() {
    points.push(thickness_sensitivity(layers, energy, i, delta))
    i = i + 1
  }
  { baseline_response: baseline, points }
}

///|
/// Propagates independent parameter uncertainties using a first-order sum of
/// squared sensitivity contributions.
pub fn propagated_uncertainty(
  points : Array[SensitivityPoint],
  standard_deviations : Array[Double],
) -> Double {
  let mut variance = 0.0
  let n = if points.length() < standard_deviations.length() {
    points.length()
  } else {
    standard_deviations.length()
  }
  let mut i = 0
  while i < n {
    let contribution = points[i].derivative * standard_deviations[i]
    variance = variance + contribution * contribution
    i = i + 1
  }
  variance.sqrt()
}

///|
/// Returns a transmission interval from a central value and uncertainty.
pub fn response_interval(
  response : Double,
  uncertainty : Double,
) -> (Double, Double) {
  let spread = if uncertainty < 0.0 { -uncertainty } else { uncertainty }
  (
    if response - spread < 0.0 {
      0.0
    } else {
      response - spread
    },
    if response + spread > 1.0 {
      1.0
    } else {
      response + spread
    },
  )
}

///|
/// Calculates the local response surface for a thickness multiplier grid.
pub fn thickness_response_surface(
  layers : Array[ShieldingLayer],
  energy : Double,
  multipliers : Array[Double],
) -> Array[(Double, Double)] {
  let result = []
  let mut i = 0
  while i < multipliers.length() {
    let scaled = scale_layers(layers, multipliers[i])
    let response = LayerStack::from_layers(scaled).analytic_transmission(energy)
    result.push((multipliers[i], response))
    i = i + 1
  }
  result
}

///|
/// Returns a conservative relative uncertainty for a binomial transmission
/// estimate, useful before a Monte Carlo run is allocated.
pub fn anticipated_transmission_sem(
  transmission : Double,
  histories : Int,
) -> Double {
  if histories <= 0 {
    0.0
  } else {
    let p = clamp_probability(transmission)
    (p * (1.0 - p) / histories.to_double()).sqrt()
  }
}

///|
/// Returns a history count required for a target absolute SEM.
pub fn histories_for_sem(transmission : Double, target_sem : Double) -> Int {
  if target_sem <= 0.0 {
    return 0
  }
  let p = clamp_probability(transmission)
  let estimate = p * (1.0 - p) / (target_sem * target_sem)
  estimate.ceil().to_int()
}
