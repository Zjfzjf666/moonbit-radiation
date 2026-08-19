// Production uncertainty budgets and deterministic sensitivity calculations.

///|
/// Propagates independent standard deviations through a weighted sum.
pub fn weighted_sum_uncertainty(
  values : Array[Double],
  uncertainties : Array[Double],
  weights : Array[Double],
) -> Double {
  let mut variance = 0.0
  let mut i = 0
  while i < values.length() {
    let uncertainty = if i < uncertainties.length() {
      uncertainties[i].abs()
    } else {
      0.0
    }
    let weight = if i < weights.length() { weights[i] } else { 1.0 }
    variance = variance + weight * weight * uncertainty * uncertainty
    i = i + 1
  }
  variance.sqrt()
}

///|
/// Propagates relative thickness uncertainty to a narrow-beam transmission.
pub fn transmission_thickness_uncertainty(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
  relative_sigma : Double,
) -> Double {
  let transmission = @math.exp(
    -material.get_total_mu(energy_mev) * thickness_cm.max(0.0),
  )
  transmission *
  material.get_total_mu(energy_mev).abs() *
  thickness_cm.max(0.0) *
  relative_sigma.abs()
}

///|
/// Propagates relative energy uncertainty by finite difference.
pub fn transmission_energy_uncertainty(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
  relative_sigma : Double,
) -> Double {
  let step = energy_mev.abs().max(1.0e-6) * relative_sigma.abs()
  let upper = @math.exp(
    -material.get_total_mu(energy_mev + step) * thickness_cm.max(0.0),
  )
  let lower = @math.exp(
    -material.get_total_mu((energy_mev - step).max(1.0e-6)) *
    thickness_cm.max(0.0),
  )
  (upper - lower).abs() * 0.5
}

///|
/// Combines independent transmission uncertainty components.
pub fn transmission_uncertainty_budget(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
  thickness_relative_sigma : Double,
  energy_relative_sigma : Double,
) -> Double {
  let thickness = transmission_thickness_uncertainty(
    material, energy_mev, thickness_cm, thickness_relative_sigma,
  )
  let energy = transmission_energy_uncertainty(
    material, energy_mev, thickness_cm, energy_relative_sigma,
  )
  (thickness * thickness + energy * energy).sqrt()
}

///|
/// Computes a finite-difference sensitivity coefficient for one parameter.
pub fn finite_difference_sensitivity(
  baseline : Double,
  perturbed : Double,
  parameter_step : Double,
) -> Double {
  safe_ratio(perturbed - baseline, parameter_step)
}

///|
/// Computes transmission sensitivity to material thickness.
pub fn material_thickness_response_sensitivity(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
) -> Double {
  -material.get_total_mu(energy_mev) *
  @math.exp(-material.get_total_mu(energy_mev) * thickness_cm.max(0.0))
}

///|
/// Computes transmission sensitivity to material density.
pub fn material_density_response_sensitivity(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
) -> Double {
  let mu = material.get_total_mu(energy_mev)
  -mu * thickness_cm.max(0.0) * @math.exp(-mu * thickness_cm.max(0.0))
}

///|
/// Produces a one-parameter sensitivity curve.
pub fn sensitivity_curve(
  material : Material,
  energy_mev : Double,
  thicknesses : Array[Double],
) -> Array[RegressionPoint] {
  let result = []
  let mut i = 0
  while i < thicknesses.length() {
    let thickness = thicknesses[i].max(0.0)
    result.push(
      calibration_point(
        thickness,
        material_thickness_response_sensitivity(material, energy_mev, thickness),
        1.0,
        "thickness-" + i.to_string(),
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Samples a deterministic response ensemble using independent density and thickness perturbations.
pub fn sample_response_ensemble(
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
  density_relative_sigma : Double,
  thickness_relative_sigma : Double,
  samples : Int,
  seed : Int64,
) -> Array[Double] {
  let count = samples.max(0)
  let prng = PRNG::new(seed)
  let responses = []
  let mut i = 0
  while i < count {
    let density = perturb_positive(
      material.density,
      density_relative_sigma,
      prng,
    )
    let thickness = perturb_positive(
      thickness_cm.max(1.0e-12),
      thickness_relative_sigma,
      prng,
    )
    let corrected = density_corrected_material(material, density)
    responses.push(@math.exp(-corrected.get_total_mu(energy_mev) * thickness))
    i = i + 1
  }
  responses
}

///|
/// Returns a response interval from a deterministic uncertainty ensemble.
pub fn response_ensemble_interval(
  values : Array[Double],
) -> (Double, Double, Double) {
  let stats = statistics_of(values)
  (stats.mean(), array_quantile(values, 0.025), array_quantile(values, 0.975))
}

///|
/// Computes the rank-order contribution of each uncertainty source.
pub fn uncertainty_contributions(
  contributions : Array[Double],
) -> Array[Double] {
  let total = array_sum(contributions.map(value => value.abs())).max(1.0e-30)
  contributions.map(value => value.abs() / total)
}

///|
/// Returns the dominant uncertainty source index.
pub fn dominant_uncertainty(contributions : Array[Double]) -> Int? {
  if contributions.length() == 0 {
    return None
  }
  let mut index = 0
  let mut value = contributions[0].abs()
  let mut i = 1
  while i < contributions.length() {
    if contributions[i].abs() > value {
      value = contributions[i].abs()
      index = i
    }
    i = i + 1
  }
  Some(index)
}

///|
/// Computes a conservative design margin from relative uncertainty.
pub fn uncertainty_design_margin(
  transmission : Double,
  uncertainty : Double,
  target : Double,
) -> Double {
  design_target(target) - (transmission + uncertainty.abs())
}

///|
/// Returns whether a design remains feasible after its uncertainty margin.
pub fn uncertainty_safe_design(
  design : ShieldingDesign,
  uncertainty : Double,
  target : Double,
) -> Bool {
  design.transmission + uncertainty.abs() <= design_target(target)
}

///|
/// Produces a compact uncertainty budget summary.
pub fn uncertainty_budget_summary(
  transmission : Double,
  thickness_component : Double,
  energy_component : Double,
  target : Double,
) -> String {
  let total = (thickness_component * thickness_component +
  energy_component * energy_component).sqrt()
  "transmission=" +
  transmission.to_string() +
  ",uncertainty=" +
  total.to_string() +
  ",margin=" +
  uncertainty_design_margin(transmission, total, target).to_string()
}
