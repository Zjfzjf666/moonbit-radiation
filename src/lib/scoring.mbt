// Energy and quality scoring for acceptance reports.

///|
/// Builds an energy budget from a transport result and monoenergetic source.
pub fn energy_balance(
  result : TransportResult,
  incident_energy_mev : Double,
) -> EnergyBalance {
  let incident = if incident_energy_mev < 0.0 {
    0.0
  } else {
    incident_energy_mev * result.histories.to_double()
  }
  let transmitted = result.mean_transmitted_energy *
    result.transmitted.to_double()
  let deposited = result.mean_deposited_energy * result.histories.to_double()
  let escaped = incident - transmitted - deposited
  let safe_escaped = if escaped < 0.0 { 0.0 } else { escaped }
  let accounted = transmitted + deposited + safe_escaped
  let residual = incident - accounted
  {
    incident_mev: incident,
    transmitted_mev: transmitted,
    deposited_mev: deposited,
    escaped_mev: safe_escaped,
    residual_mev: residual,
    relative_residual: if incident <= 1.0e-30 {
      0.0
    } else {
      residual / incident
    },
    passed: residual.abs() <= incident * 1.0e-9 + 1.0e-9,
  }
}

///|
/// Returns normalized deposition fractions by layer.
pub fn layer_deposition_fractions(result : TransportResult) -> Array[Double] {
  let values = Array::make(result.energy_deposition.length(), 0.0)
  let total = result.mean_deposited_energy
  if total <= 0.0 {
    return values
  }
  let mut i = 0
  while i < values.length() {
    values[i] = result.energy_deposition[i] / total
    i = i + 1
  }
  values
}

///|
/// Returns normalized interaction channel fractions for one layer.
pub fn interaction_fractions(
  tally : InteractionTally,
) -> (Double, Double, Double) {
  let total = tally.photoelectric + tally.compton + tally.pair_production
  if total == 0 {
    (0.0, 0.0, 0.0)
  } else {
    let denominator = total.to_double()
    (
      tally.photoelectric.to_double() / denominator,
      tally.compton.to_double() / denominator,
      tally.pair_production.to_double() / denominator,
    )
  }
}

///|
/// Calculates quality indicators for an extended result and its stack.
pub fn quality_metrics(
  result : TransportResult,
  layers : Array[ShieldingLayer],
  incident_energy_mev : Double,
) -> QualityMetrics {
  let transport_audit = audit_transport(result)
  let layer_audit = audit_layers(layers)
  let balance = energy_balance(result, incident_energy_mev)
  {
    probability_conservation: result.terminal_fraction() >= 0.999999 &&
    result.terminal_fraction() <= 1.000001,
    energy_conservation: balance.passed,
    geometry_valid: layer_audit.passed,
    tally_dimensions_valid: result.energy_deposition.length() ==
    result.interaction_tallies.length(),
    warnings: layer_audit.count_severity(AuditSeverity::Warning) +
    transport_audit.count_severity(AuditSeverity::Warning),
    errors: layer_audit.count_severity(AuditSeverity::Error) +
    transport_audit.count_severity(AuditSeverity::Error),
  }
}

///|
/// Returns the total number of virtual collisions in a result.
pub fn total_virtual_collisions(result : TransportResult) -> Int {
  let mut total = 0
  let mut i = 0
  while i < result.interaction_tallies.length() {
    total = total + result.interaction_tallies[i].virtual_collisions
    i = i + 1
  }
  total
}

///|
/// Returns the virtual-collision acceptance ratio for a layer.
pub fn real_collision_ratio(
  result : TransportResult,
  layer_index : Int,
) -> Double {
  match result.interaction_tallies.get(layer_index) {
    Some(tally) => {
      let real = tally.photoelectric + tally.compton + tally.pair_production
      let total = real + tally.virtual_collisions
      safe_ratio(real.to_double(), total.to_double())
    }
    None => 0.0
  }
}
