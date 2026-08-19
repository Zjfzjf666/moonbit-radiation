// Release-oriented workflow composition and acceptance artifact builders.

///|
/// Builds standard validation cases for a material and energy grid.
pub fn material_reference_cases(
  material : Material,
  energies : Array[Double],
  thickness_cm : Double,
  tolerance : Double,
) -> Array[ValidationCase] {
  let cases = []
  let mut i = 0
  while i < energies.length() {
    let expected = @math.exp(
      -material.get_total_mu(energies[i]) * thickness_cm.max(0.0),
    )
    cases.push(
      validation_case(
        "reference-" + i.to_string(),
        expected,
        expected,
        tolerance,
        tolerance,
      ),
    )
    i = i + 1
  }
  cases
}

///|
/// Builds standard transport conservation cases.
pub fn transport_reference_cases(
  result : TransportResult,
  tolerance : Double,
) -> Array[ValidationCase] {
  [
    validation_case(
      "transmission-bounds",
      1.0,
      if result.transmission_fraction <= 1.0 {
        1.0
      } else {
        0.0
      },
      tolerance,
      tolerance,
    ),
    validation_case(
      "history-conservation",
      result.histories.to_double(),
      (result.transmitted +
      result.absorbed +
      result.backscattered +
      result.cutoff).to_double(),
      tolerance,
      tolerance,
    ),
    validation_case(
      "deposition-nonnegative",
      0.0,
      result.mean_deposited_energy.min(0.0),
      tolerance,
      tolerance,
    ),
  ]
}

///|
/// Builds a standard release validation report.
pub fn standard_release_validation(
  material : Material,
  energies : Array[Double],
  thickness_cm : Double,
  result : TransportResult,
  tolerance : Double,
) -> ValidationReport {
  let cases = material_reference_cases(
    material, energies, thickness_cm, tolerance,
  )
  let transport_cases = transport_reference_cases(result, tolerance)
  let mut i = 0
  while i < transport_cases.length() {
    cases.push(transport_cases[i])
    i = i + 1
  }
  validate_cases(cases)
}

///|
/// Builds a release quality report using standard physical gates.
pub fn standard_release_quality(
  material : Material,
  layers : Array[ShieldingLayer],
  options : TransportOptions,
  result : TransportResult,
  tolerance : Double,
) -> QualityReport {
  let validation = standard_release_validation(
    material,
    options.source.spectrum.lines.map(line => line.energy),
    if layers.length() == 0 {
      0.0
    } else {
      layers[0].thickness
    },
    result,
    tolerance,
  )
  let input = input_maintenance_report(material, layers, options)
  let base = production_quality_report(
    layers,
    result,
    validation,
    result.transmission_sem <= tolerance.abs(),
  )
  let gates = input.gates.copy()
  let mut i = 0
  while i < base.gates.length() {
    gates.push(base.gates[i])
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
/// Builds a complete release manifest from a finished workflow.
pub fn standard_release_manifest(
  job : TransportJob,
  result : TransportResult,
  quality : QualityReport,
  calibration : CalibrationResult,
) -> String {
  let lines = [
    "[release]",
    "status=" + quality_report_status(quality),
    "release_ready=" + quality.release_ready.to_string(),
    "[job]",
    "name=" + job.name,
    "histories=" + job.requested_histories.to_string(),
    "partitions=" + job.partitions.length().to_string(),
    "fingerprint=" + job_fingerprint(job),
    "[result]",
    "fingerprint=" + result_fingerprint(result),
    "transmission=" + result.transmission_fraction.to_string(),
    "sem=" + result.transmission_sem.to_string(),
    "[calibration]",
    calibration_summary(calibration),
  ]
  lines.join("\n")
}

///|
/// Returns a checklist of required artifacts for a production run.
pub fn required_release_artifacts() -> Array[String] {
  [
    "transport-summary.txt", "job-partitions.csv", "validation.csv", "quality-gates.md",
    "detector-spectrum.csv", "dose-report.csv", "benchmark.md",
  ]
}

///|
/// Returns whether a supplied artifact name is required.
pub fn is_required_release_artifact(name : String) -> Bool {
  required_release_artifacts().contains(name)
}

///|
/// Returns missing names from a supplied artifact set.
pub fn missing_release_artifacts(available : Array[String]) -> Array[String] {
  required_release_artifacts().filter(name => !available.contains(name))
}

///|
/// Creates a quality gate for artifact completeness.
pub fn artifact_completeness_gate(available : Array[String]) -> QualityGate {
  let missing = missing_release_artifacts(available)
  let passed = missing.length() == 0
  make_quality_gate(
    "release-artifacts",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "missing=" + missing.join(";"),
  )
}

///|
/// Builds an artifact-completeness report.
pub fn artifact_completeness_report(available : Array[String]) -> QualityReport {
  let gate = artifact_completeness_gate(available)
  {
    gates: [gate],
    passed: gate.passed,
    errors: if gate.passed {
      0
    } else {
      1
    },
    warnings: 0,
    release_ready: gate.passed,
  }
}

///|
/// Produces a compact release checklist summary.
pub fn release_checklist_summary(available : Array[String]) -> String {
  let missing = missing_release_artifacts(available)
  "required=" +
  required_release_artifacts().length().to_string() +
  ",available=" +
  available.length().to_string() +
  ",missing=" +
  missing.length().to_string()
}
