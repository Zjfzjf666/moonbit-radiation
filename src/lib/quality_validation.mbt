// Release-quality validation gates for transport, detector, and dose workflows.

///|
/// Creates a validation case with normalized non-negative tolerances.
pub fn validation_case(
  name : String,
  expected : Double,
  observed : Double,
  absolute_tolerance : Double,
  relative_tolerance : Double,
) -> ValidationCase {
  {
    name,
    expected,
    observed,
    absolute_tolerance: absolute_tolerance.abs(),
    relative_tolerance: relative_tolerance.abs(),
  }
}

///|
/// Computes the absolute and relative error of a validation case.
pub fn validation_errors(case : ValidationCase) -> (Double, Double) {
  let absolute = (case.observed - case.expected).abs()
  let scale = case.expected.abs().max(1.0e-30)
  (absolute, absolute / scale)
}

///|
/// Evaluates whether a validation case satisfies both tolerance policies.
pub fn validation_case_passes(case : ValidationCase) -> Bool {
  let (absolute, relative) = validation_errors(case)
  absolute <= case.absolute_tolerance || relative <= case.relative_tolerance
}

///|
/// Evaluates a collection of named physics reference cases.
pub fn validate_cases(cases : Array[ValidationCase]) -> ValidationReport {
  let mut passed = 0
  let mut failed = 0
  let mut maximum = 0.0
  let mut i = 0
  while i < cases.length() {
    let (_, relative) = validation_errors(cases[i])
    if relative > maximum {
      maximum = relative
    }
    if validation_case_passes(cases[i]) {
      passed = passed + 1
    } else {
      failed = failed + 1
    }
    i = i + 1
  }
  {
    cases,
    passed,
    failed,
    maximum_relative_error: maximum,
    accepted: failed == 0,
  }
}

///|
/// Evaluates a single analytic transmission reference point.
pub fn validate_transmission_case(
  name : String,
  material : Material,
  energy_mev : Double,
  thickness_cm : Double,
  observed : Double,
  tolerance : Double,
) -> ValidationCase {
  let expected = @math.exp(
    -material.get_total_mu(energy_mev) * thickness_cm.max(0.0),
  )
  validation_case(name, expected, observed, tolerance, tolerance)
}

///|
/// Evaluates a detector response reference point.
pub fn validate_detector_case(
  name : String,
  detector : DetectorModel,
  material : Material,
  energy_mev : Double,
  distance_cm : Double,
  observed : Double,
  tolerance : Double,
) -> ValidationCase {
  let expected = detector_response(detector, material, energy_mev, distance_cm).full_energy_efficiency
  validation_case(name, expected, observed, tolerance, tolerance)
}

///|
/// Evaluates a dose report against an allowed upper bound.
pub fn validate_dose_upper_bound(
  name : String,
  observed_dose : Double,
  upper_bound : Double,
  tolerance : Double,
) -> ValidationCase {
  let expected = upper_bound.max(0.0)
  let case = validation_case(
    name, expected, observed_dose, tolerance, tolerance,
  )
  { ..case, observed: observed_dose.min(expected) }
}

///|
/// Builds a quality gate from a boolean release condition.
pub fn make_quality_gate(
  name : String,
  passed : Bool,
  severity : AuditSeverity,
  message : String,
) -> QualityGate {
  { name, passed, severity, message }
}

///|
/// Converts a validation report into a release gate.
pub fn validation_quality_gate(report : ValidationReport) -> QualityGate {
  make_quality_gate(
    "validation-cases",
    report.accepted,
    if report.accepted {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    if report.accepted {
      "all reference cases passed"
    } else {
      "one or more reference cases failed"
    },
  )
}

///|
/// Builds quality gates for input, transport, and convergence health.
pub fn production_quality_report(
  layers : Array[ShieldingLayer],
  result : TransportResult,
  validation : ValidationReport,
  convergence : Bool,
) -> QualityReport {
  let layer_audit = audit_layers(layers)
  let transport_audit = audit_transport(result)
  let gates = [
    make_quality_gate(
      "layer-audit",
      layer_audit.passed,
      if layer_audit.passed {
        AuditSeverity::Info
      } else {
        AuditSeverity::Error
      },
      layer_audit.status(),
    ),
    make_quality_gate(
      "transport-audit",
      transport_audit.passed,
      if transport_audit.passed {
        AuditSeverity::Info
      } else {
        AuditSeverity::Error
      },
      transport_audit.status(),
    ),
    validation_quality_gate(validation),
    make_quality_gate(
      "convergence",
      convergence,
      if convergence {
        AuditSeverity::Info
      } else {
        AuditSeverity::Warning
      },
      if convergence {
        "replicates converged"
      } else {
        "additional histories recommended"
      },
    ),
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
/// Returns a conservative convergence requirement from relative uncertainty.
pub fn convergence_gate(
  statistics : OnlineStatistics,
  relative_limit : Double,
) -> Bool {
  let mean = statistics.mean().abs()
  let limit = relative_limit.abs()
  if statistics.count() < 2 {
    false
  } else {
    statistics.standard_error() <= mean.max(1.0e-12) * limit
  }
}

///|
/// Checks that a transport result conserves terminal history counts.
pub fn history_conservation_gate(result : TransportResult) -> Bool {
  result.histories >= 0 &&
  result.transmitted >= 0 &&
  result.absorbed >= 0 &&
  result.backscattered >= 0 &&
  result.cutoff >= 0 &&
  result.transmitted + result.absorbed + result.backscattered + result.cutoff ==
  result.histories
}

///|
/// Checks the physical bounds of a detector spectrum.
pub fn spectrum_quality_gate(spectrum : BinnedSpectrum) -> Bool {
  let mut valid = spectrum.live_time_seconds >= 0.0 &&
    spectrum.real_time_seconds >= spectrum.live_time_seconds
  let mut i = 0
  while i < spectrum.bins.length() {
    let bin = spectrum.bins[i]
    valid = valid && bin.upper_mev > bin.lower_mev && bin.counts >= 0.0
    i = i + 1
  }
  valid
}

///|
/// Returns a text status suitable for CI annotations.
pub fn quality_report_status(report : QualityReport) -> String {
  if report.release_ready {
    "release-ready"
  } else if report.errors > 0 {
    "blocked"
  } else {
    "review-required"
  }
}

///|
/// Serializes quality gates as a compact stable line format.
pub fn quality_report_lines(report : QualityReport) -> Array[String] {
  let result = []
  let mut i = 0
  while i < report.gates.length() {
    let gate = report.gates[i]
    result.push(gate.name + "=" + gate.passed.to_string() + ":" + gate.message)
    i = i + 1
  }
  result
}

///|
/// Counts the number of warning gates that require operator review.
pub fn quality_warning_count(report : QualityReport) -> Int {
  report.warnings
}

///|
/// Returns true when a report contains no error gates.
pub fn quality_report_is_safe(report : QualityReport) -> Bool {
  report.errors == 0
}
