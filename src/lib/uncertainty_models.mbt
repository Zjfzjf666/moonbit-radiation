// Deterministic uncertainty propagation for material and geometry tolerances.

///|
/// Computes a bounded normal perturbation around a positive nominal value.
pub fn perturb_positive(
  nominal : Double,
  relative_standard_deviation : Double,
  prng : PRNG,
) -> Double {
  let spread = if relative_standard_deviation < 0.0 {
    0.0
  } else {
    relative_standard_deviation
  }
  let sample = nominal * (1.0 + sample_normal(prng, 0.0, spread))
  if sample <= 0.0 {
    nominal * 1.0e-6
  } else {
    sample
  }
}

///|
/// Computes an uncertainty estimate from a response array.
pub fn uncertainty_from_samples(values : Array[Double]) -> UncertaintyEstimate {
  let stats = statistics_of(values)
  let interval = stats.confidence_interval()
  {
    samples: stats.count(),
    mean_response: stats.mean(),
    standard_deviation: stats.standard_deviation(),
    lower_95: interval.lower_95,
    upper_95: interval.upper_95,
    minimum: stats.min(),
    maximum: stats.max(),
  }
}

///|
/// Propagates independent thickness and energy tolerances through an
/// analytical stack response.
pub fn sample_analytical_uncertainty(
  layers : Array[ShieldingLayer],
  energy : Double,
  thickness_relative_sigma : Double,
  energy_relative_sigma : Double,
  samples : Int,
  seed : Int64,
) -> UncertaintyEstimate {
  let count = if samples < 0 { 0 } else { samples }
  let values = []
  let prng = PRNG::new(seed)
  let mut i = 0
  while i < count {
    let thickness_scale = perturb_positive(1.0, thickness_relative_sigma, prng)
    let energy_value = perturb_positive(energy, energy_relative_sigma, prng)
    let sampled_layers = scale_layers(layers, thickness_scale)
    values.push(
      LayerStack::from_layers(sampled_layers).analytic_transmission(
        energy_value,
      ),
    )
    i = i + 1
  }
  uncertainty_from_samples(values)
}

///|
/// Sweeps a common thickness multiplier and records optical depth.
pub fn thickness_parameter_sweep(
  layers : Array[ShieldingLayer],
  energy : Double,
  minimum_multiplier : Double,
  maximum_multiplier : Double,
  samples : Int,
) -> Array[ParameterSweepPoint] {
  let count = if samples < 2 { 2 } else { samples }
  let lo = if minimum_multiplier < 0.0 { 0.0 } else { minimum_multiplier }
  let hi = if maximum_multiplier > lo { maximum_multiplier } else { lo }
  let result = []
  let mut i = 0
  while i < count {
    let fraction = i.to_double() / (count - 1).to_double()
    let multiplier = lo * (1.0 - fraction) + hi * fraction
    let scaled = scale_layers(layers, multiplier)
    let stack = LayerStack::from_layers(scaled)
    result.push(ParameterSweepPoint::{
      parameter: multiplier,
      response: stack.analytic_transmission(energy),
      optical_depth: stack.optical_depth(energy),
    })
    i = i + 1
  }
  result
}

///|
/// Returns an uncertainty-expanded interval clipped to physical probabilities.
pub fn probability_interval(estimate : UncertaintyEstimate) -> (Double, Double) {
  (clamp_probability(estimate.lower_95), clamp_probability(estimate.upper_95))
}

///|
/// Returns the relative width of an uncertainty interval.
pub fn uncertainty_relative_width(estimate : UncertaintyEstimate) -> Double {
  if estimate.mean_response.abs() <= 1.0e-30 {
    0.0
  } else {
    (estimate.upper_95 - estimate.lower_95).abs() / estimate.mean_response.abs()
  }
}

///|
/// Returns a deterministic set of material density scenarios.
pub fn density_scenarios(
  material : Material,
  relative_sigma : Double,
  samples : Int,
  seed : Int64,
) -> Array[Material] {
  let result = []
  let count = if samples < 0 { 0 } else { samples }
  let prng = PRNG::new(seed)
  let mut i = 0
  while i < count {
    let density = perturb_positive(material.density, relative_sigma, prng)
    result.push(Material::{
      name: material.name + " scenario " + i.to_string(),
      density,
      energy_grid: material.energy_grid,
      mass_atten_total: material.mass_atten_total,
      mass_photoelectric: material.mass_photoelectric,
      mass_compton: material.mass_compton,
      mass_pair_prod: material.mass_pair_prod,
    })
    i = i + 1
  }
  result
}

///|
/// Returns a response vector from a material scenario ensemble.
pub fn scenario_responses(
  materials : Array[Material],
  energy : Double,
  thickness : Double,
) -> Array[Double] {
  let result = []
  let mut i = 0
  while i < materials.length() {
    result.push(@math.exp(-materials[i].get_total_mu(energy) * thickness))
    i = i + 1
  }
  result
}
