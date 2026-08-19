// Physical limit and safety-margin helpers for production calculations.

///|
/// Clamps a cross-section value to a physical non-negative range.
pub fn physical_cross_section(value : Double) -> Double {
  if value.is_nan() || value.is_inf() {
    0.0
  } else {
    value.max(0.0)
  }
}

///|
/// Clamps a deposited energy value to a source-energy budget.
pub fn physical_deposition(value : Double, incident_energy : Double) -> Double {
  physical_cross_section(value).min(incident_energy.max(0.0))
}

///|
/// Returns a transmission value clipped to probability bounds.
pub fn physical_transmission(value : Double) -> Double {
  clamp_probability(value)
}

///|
/// Computes a conservative upper transmission from uncertainty.
pub fn upper_transmission_bound(
  transmission : Double,
  uncertainty : Double,
) -> Double {
  physical_transmission(transmission + uncertainty.abs())
}

///|
/// Computes a conservative lower transmission from uncertainty.
pub fn lower_transmission_bound(
  transmission : Double,
  uncertainty : Double,
) -> Double {
  physical_transmission(transmission - uncertainty.abs())
}

///|
/// Computes an optical-depth uncertainty from a transmission interval.
pub fn optical_depth_uncertainty(
  transmission : Double,
  uncertainty : Double,
) -> Double {
  let upper = optical_depth_from_transmission(
    lower_transmission_bound(transmission, uncertainty),
  )
  let lower = optical_depth_from_transmission(
    upper_transmission_bound(transmission, uncertainty),
  )
  (upper - lower).abs() * 0.5
}

///|
/// Returns whether a dose value is physically usable.
pub fn physical_dose(value : Double) -> Double {
  if value.is_nan() || value.is_inf() {
    0.0
  } else {
    value.max(0.0)
  }
}

///|
/// Returns a positive mass with a minimum numerical floor.
pub fn physical_mass(value : Double) -> Double {
  physical_dose(value).max(1.0e-12)
}

///|
/// Returns whether an exposure report has valid non-negative outputs.
pub fn exposure_physical(report : ExposureReport) -> Bool {
  report.unshielded_dose_gy >= 0.0 &&
  report.shielded_dose_gy >= 0.0 &&
  report.annualized_dose_gy >= 0.0 &&
  report.reduction_fraction >= 0.0 &&
  report.reduction_fraction <= 1.0
}

///|
/// Creates an exposure physicality gate.
pub fn exposure_physical_gate(report : ExposureReport) -> QualityGate {
  let passed = exposure_physical(report)
  make_quality_gate(
    "exposure-physicality",
    passed,
    AuditSeverity::Error,
    report.scenario_name,
  )
}

///|
/// Returns whether all score values are finite and non-negative.
pub fn field_physical(mesh : Mesh3D) -> Bool {
  let mut valid = true
  let mut i = 0
  while i < mesh.scores.length() {
    valid = valid &&
      mesh.scores[i] >= 0.0 &&
      !mesh.scores[i].is_nan() &&
      !mesh.scores[i].is_inf()
    i = i + 1
  }
  valid
}

///|
/// Creates a field physicality gate.
pub fn field_physical_gate(mesh : Mesh3D) -> QualityGate {
  let passed = field_physical(mesh)
  make_quality_gate(
    "field-physicality",
    passed,
    AuditSeverity::Error,
    "cells=" + mesh.cell_count().to_string(),
  )
}

///|
/// Creates a result physicality gate.
pub fn transport_physical_gate(result : TransportResult) -> QualityGate {
  let passed = result_probability_bounds(result) &&
    result.mean_deposited_energy >= 0.0
  make_quality_gate(
    "transport-physicality",
    passed,
    AuditSeverity::Error,
    result_fingerprint(result),
  )
}

///|
/// Builds physicality gates for a complete run.
pub fn physicality_report(
  result : TransportResult,
  mesh : Mesh3D,
  exposure : ExposureReport,
) -> QualityReport {
  let gates = [
    transport_physical_gate(result),
    field_physical_gate(mesh),
    exposure_physical_gate(exposure),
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
/// Produces a compact physicality summary.
pub fn physicality_summary(report : QualityReport) -> String {
  "status=" +
  quality_report_status(report) +
  ",errors=" +
  report.errors.to_string() +
  ",warnings=" +
  report.warnings.to_string()
}
