// Material sensitivity workflows for design margins and release review.

///|
/// Computes material attenuation sensitivity over an energy grid.
pub fn material_attenuation_sensitivity(
  material : Material,
  energies : Array[Double],
  relative_step : Double,
) -> Array[RegressionPoint] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    result.push(
      calibration_point(
        energies[i],
        attenuation_derivative(material, energies[i], relative_step),
        1.0,
        "attenuation-" + i.to_string(),
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Computes a transmission sensitivity curve over energy.
pub fn material_transmission_sensitivity(
  material : Material,
  thickness_cm : Double,
  energies : Array[Double],
  relative_step : Double,
) -> Array[RegressionPoint] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    let step = energies[i].abs().max(1.0e-6) * relative_step.abs().max(1.0e-8)
    let upper = @math.exp(
      -material.get_total_mu(energies[i] + step) * thickness_cm.max(0.0),
    )
    let lower = @math.exp(
      -material.get_total_mu((energies[i] - step).max(1.0e-6)) *
      thickness_cm.max(0.0),
    )
    result.push(
      calibration_point(
        energies[i],
        (upper - lower) / (2.0 * step),
        1.0,
        "transmission-" + i.to_string(),
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Returns the maximum absolute sensitivity in a curve.
pub fn maximum_curve_sensitivity(points : Array[RegressionPoint]) -> Double {
  array_maximum(points.map(point => point.y.abs()))
}

///|
/// Creates a sensitivity acceptance gate.
pub fn sensitivity_gate(
  points : Array[RegressionPoint],
  maximum_allowed : Double,
) -> QualityGate {
  let observed = maximum_curve_sensitivity(points)
  metric_limit_gate(
    "material-sensitivity",
    observed,
    maximum_allowed,
    AuditSeverity::Warning,
  )
}

///|
/// Computes the sensitivity of a mixture response.
pub fn mixture_sensitivity_curve(
  materials : Array[Material],
  fractions : Array[Double],
  energies : Array[Double],
  relative_step : Double,
) -> Array[RegressionPoint] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    let step = energies[i].abs().max(1.0e-6) * relative_step.abs().max(1.0e-8)
    let upper = composition_attenuation(
      materials,
      fractions,
      energies[i] + step,
    )
    let lower = composition_attenuation(
      materials,
      fractions,
      (energies[i] - step).max(1.0e-6),
    )
    result.push(
      calibration_point(
        energies[i],
        (upper - lower) / (2.0 * step),
        1.0,
        "mixture-" + i.to_string(),
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Builds a report for material sensitivity and table integrity.
pub fn material_sensitivity_quality(
  material : Material,
  energies : Array[Double],
  maximum_allowed : Double,
) -> QualityReport {
  let points = material_attenuation_sensitivity(material, energies, 1.0e-4)
  let gates = [
    material_maintenance_gate(material),
    sensitivity_gate(points, maximum_allowed),
  ]
  let mut errors = 0
  let mut warnings = 0
  let mut passed = true
  let mut i = 0
  while i < gates.length() {
    if !gates[i].passed {
      passed = false
    }
    match gates[i].severity {
      AuditSeverity::Error => errors = errors + 1
      AuditSeverity::Warning => warnings = warnings + 1
      AuditSeverity::Info => ()
    }
    i = i + 1
  }
  { gates, passed, errors, warnings, release_ready: passed && errors == 0 }
}

///|
/// Produces a compact material sensitivity summary.
pub fn material_sensitivity_summary(
  material : Material,
  energies : Array[Double],
) -> String {
  let points = material_attenuation_sensitivity(material, energies, 1.0e-4)
  "material=" +
  material.name +
  ",energies=" +
  energies.length().to_string() +
  ",maximum_sensitivity=" +
  maximum_curve_sensitivity(points).to_string()
}
