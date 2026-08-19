// Extended transport metrics for operations dashboards.

///|
/// Returns the absorbed history fraction.
pub fn absorbed_fraction(result : TransportResult) -> Double {
  safe_ratio(result.absorbed.to_double(), result.histories.to_double())
}

///|
/// Returns the backscatter history fraction.
pub fn backscatter_fraction(result : TransportResult) -> Double {
  safe_ratio(result.backscattered.to_double(), result.histories.to_double())
}

///|
/// Returns the cutoff history fraction.
pub fn transport_cutoff_fraction_extended(result : TransportResult) -> Double {
  safe_ratio(result.cutoff.to_double(), result.histories.to_double())
}

///|
/// Returns the recorded-history fraction.
pub fn recorded_history_fraction(result : TransportResult) -> Double {
  safe_ratio(
    result.recorded_histories.length().to_double(),
    result.histories.to_double(),
  )
}

///|
/// Returns the mean deposition per absorbed history.
pub fn deposition_per_absorbed(result : TransportResult) -> Double {
  safe_ratio(result.mean_deposited_energy, result.absorbed.to_double())
}

///|
/// Returns the transmitted-energy fraction.
pub fn transmitted_energy_fraction(
  result : TransportResult,
  incident_energy : Double,
) -> Double {
  safe_ratio(result.mean_transmitted_energy, incident_energy)
}

///|
/// Returns a normalized transport uncertainty.
pub fn normalized_transport_uncertainty(result : TransportResult) -> Double {
  safe_ratio(
    result.transmission_sem,
    result.transmission_fraction.abs().max(1.0e-12),
  )
}

///|
/// Returns a terminal-count checksum.
pub fn terminal_count_checksum(result : TransportResult) -> Int {
  result.transmitted * 31 +
  result.absorbed * 17 +
  result.backscattered * 13 +
  result.cutoff * 7
}

///|
/// Returns a deposition checksum.
pub fn deposition_checksum(result : TransportResult) -> Double {
  array_sum(result.energy_deposition.map(value => value.abs()))
}

///|
/// Returns a transport quality score.
pub fn transport_quality_score(result : TransportResult) -> Double {
  let factor = if history_conservation_gate(result) { 1.0 } else { 0.0 }
  transmission_quality_metric(result) * factor
}

///|
/// Returns a gate for a maximum deposition value.
pub fn deposition_limit_gate(
  result : TransportResult,
  limit : Double,
) -> QualityGate {
  metric_limit_gate(
    "deposition-limit",
    result.mean_deposited_energy,
    limit,
    AuditSeverity::Error,
  )
}

///|
/// Returns a gate for a maximum uncertainty.
pub fn transport_uncertainty_gate(
  result : TransportResult,
  limit : Double,
) -> QualityGate {
  metric_limit_gate(
    "transport-uncertainty",
    normalized_transport_uncertainty(result),
    limit,
    AuditSeverity::Warning,
  )
}

///|
/// Returns a gate for recorded history coverage.
pub fn history_coverage_gate(
  result : TransportResult,
  minimum_fraction : Double,
) -> QualityGate {
  make_quality_gate(
    "history-coverage",
    recorded_history_fraction(result) >= minimum_fraction,
    AuditSeverity::Warning,
    "fraction=" + recorded_history_fraction(result).to_string(),
  )
}

///|
/// Builds an extended transport metrics report.
pub fn transport_metrics_report(
  result : TransportResult,
  incident_energy : Double,
  deposition_limit : Double,
  uncertainty_limit : Double,
) -> QualityReport {
  let gates = [
    deposition_limit_gate(result, deposition_limit),
    transport_uncertainty_gate(result, uncertainty_limit),
    history_coverage_gate(result, 0.0),
  ]
  let mut passed = true
  let mut errors = 0
  let mut warnings = 0
  let mut i = 0
  while i < gates.length() {
    passed = passed && gates[i].passed
    match gates[i].severity {
      AuditSeverity::Error => errors = errors + 1
      AuditSeverity::Warning => warnings = warnings + 1
      AuditSeverity::Info => ()
    }
    i = i + 1
  }
  let _ = incident_energy
  { gates, passed, errors, warnings, release_ready: passed && errors == 0 }
}

///|
/// Produces an extended transport metrics summary.
pub fn transport_metrics_extended_summary(result : TransportResult) -> String {
  "transmission=" +
  result.transmission_fraction.to_string() +
  ",absorbed_fraction=" +
  absorbed_fraction(result).to_string() +
  ",backscatter_fraction=" +
  backscatter_fraction(result).to_string() +
  ",cutoff_fraction=" +
  transport_cutoff_fraction_extended(result).to_string() +
  ",quality=" +
  transport_quality_score(result).to_string()
}
