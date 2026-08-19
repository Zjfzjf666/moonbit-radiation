// Quality dashboard calculations for continuous validation and review.

///|
/// Counts passed gates in a quality report.
pub fn quality_passed_gate_count(report : QualityReport) -> Int {
  let mut count = 0
  let mut i = 0
  while i < report.gates.length() {
    if report.gates[i].passed {
      count = count + 1
    }
    i = i + 1
  }
  count
}

///|
/// Computes the pass fraction of quality gates.
pub fn quality_pass_fraction(report : QualityReport) -> Double {
  safe_ratio(
    quality_passed_gate_count(report).to_double(),
    report.gates.length().to_double(),
  )
}

///|
/// Returns the names of failed gates.
pub fn failed_quality_gate_names(report : QualityReport) -> Array[String] {
  report.gates.filter(gate => !gate.passed).map(gate => gate.name)
}

///|
/// Returns the names of error gates.
pub fn error_quality_gate_names(report : QualityReport) -> Array[String] {
  report.gates
  .filter(gate => gate.severity == AuditSeverity::Error)
  .map(gate => gate.name)
}

///|
/// Merges two quality reports while preserving gate order.
pub fn merge_quality_reports(
  first : QualityReport,
  second : QualityReport,
) -> QualityReport {
  let gates = first.gates.copy()
  let mut i = 0
  while i < second.gates.length() {
    gates.push(second.gates[i])
    i = i + 1
  }
  let mut errors = 0
  let mut warnings = 0
  let mut passed = true
  i = 0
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
/// Creates a review gate from a measured metric and a limit.
pub fn metric_limit_gate(
  name : String,
  observed : Double,
  limit : Double,
  severity : AuditSeverity,
) -> QualityGate {
  let passed = observed <= limit
  make_quality_gate(
    name,
    passed,
    severity,
    "observed=" + observed.to_string() + ",limit=" + limit.to_string(),
  )
}

///|
/// Creates a convergence dashboard from replicate results.
pub fn convergence_quality_report(
  results : Array[TransportResult],
  sem_limit : Double,
  distance_limit : Double,
) -> QualityReport {
  let passed = results_converged(results, sem_limit, distance_limit)
  let gate = make_quality_gate(
    "replicate-convergence",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Warning
    },
    "replicates=" + results.length().to_string(),
  )
  {
    gates: [gate],
    passed: gate.passed,
    errors: 0,
    warnings: if gate.passed {
      0
    } else {
      1
    },
    release_ready: gate.passed,
  }
}

///|
/// Produces a stable dashboard status line.
pub fn quality_dashboard_summary(report : QualityReport) -> String {
  "status=" +
  quality_report_status(report) +
  ",pass_fraction=" +
  quality_pass_fraction(report).to_string() +
  ",failed=" +
  failed_quality_gate_names(report).join(";")
}
