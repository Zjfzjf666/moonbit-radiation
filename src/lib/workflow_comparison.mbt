// Comparative workflow helpers for baseline, candidate, and acceptance runs.

///|
/// Computes a relative improvement between baseline and candidate values.
pub fn relative_improvement(baseline : Double, candidate : Double) -> Double {
  safe_ratio(baseline - candidate, baseline.abs().max(1.0e-30))
}

///|
/// Computes transmission improvement after a design change.
pub fn transmission_improvement(
  baseline : TransportResult,
  candidate : TransportResult,
) -> Double {
  relative_improvement(
    baseline.transmission_fraction,
    candidate.transmission_fraction,
  )
}

///|
/// Computes SEM improvement after a design change.
pub fn sem_improvement(
  baseline : TransportResult,
  candidate : TransportResult,
) -> Double {
  relative_improvement(baseline.transmission_sem, candidate.transmission_sem)
}

///|
/// Computes a mesh improvement map.
pub fn mesh_improvement_map(baseline : Mesh3D, candidate : Mesh3D) -> Mesh3D {
  subtract_mesh_field(baseline, candidate)
}

///|
/// Returns a quality gate for a required transmission improvement.
pub fn transmission_improvement_gate(
  baseline : TransportResult,
  candidate : TransportResult,
  minimum_improvement : Double,
) -> QualityGate {
  let observed = transmission_improvement(baseline, candidate)
  metric_limit_gate(
    "transmission-improvement",
    minimum_improvement.max(0.0),
    observed,
    AuditSeverity::Info,
  )
}

///|
/// Returns a quality gate for a required uncertainty improvement.
pub fn sem_improvement_gate(
  baseline : TransportResult,
  candidate : TransportResult,
  minimum_improvement : Double,
) -> QualityGate {
  let observed = sem_improvement(baseline, candidate)
  metric_limit_gate(
    "sem-improvement",
    minimum_improvement.max(0.0),
    observed,
    AuditSeverity::Info,
  )
}

///|
/// Builds a comparison quality report.
pub fn workflow_comparison_report(
  baseline : TransportResult,
  candidate : TransportResult,
  minimum_improvement : Double,
) -> QualityReport {
  let gates = [
    transmission_improvement_gate(baseline, candidate, minimum_improvement),
    sem_improvement_gate(baseline, candidate, minimum_improvement),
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
  { gates, passed, errors, warnings, release_ready: passed && errors == 0 }
}

///|
/// Produces a baseline/candidate comparison record.
pub fn workflow_comparison_summary(
  baseline : TransportResult,
  candidate : TransportResult,
) -> String {
  "baseline_transmission=" +
  baseline.transmission_fraction.to_string() +
  ",candidate_transmission=" +
  candidate.transmission_fraction.to_string() +
  ",transmission_improvement=" +
  transmission_improvement(baseline, candidate).to_string() +
  ",sem_improvement=" +
  sem_improvement(baseline, candidate).to_string()
}
