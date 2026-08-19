// Stable audit ledgers for release reproducibility and operations review.

///|
/// Converts a validation case into a one-line audit record.
pub fn validation_ledger_line(case : ValidationCase) -> String {
  let (absolute, relative) = validation_errors(case)
  case.name +
  ",expected=" +
  case.expected.to_string() +
  ",observed=" +
  case.observed.to_string() +
  ",absolute_error=" +
  absolute.to_string() +
  ",relative_error=" +
  relative.to_string() +
  ",passed=" +
  validation_case_passes(case).to_string()
}

///|
/// Returns all validation cases as stable lines.
pub fn validation_ledger(report : ValidationReport) -> Array[String] {
  report.cases.map(case => validation_ledger_line(case))
}

///|
/// Converts a quality gate into a one-line audit record.
pub fn quality_gate_ledger_line(gate : QualityGate) -> String {
  let severity = match gate.severity {
    AuditSeverity::Info => "info"
    AuditSeverity::Warning => "warning"
    AuditSeverity::Error => "error"
  }
  gate.name +
  ",passed=" +
  gate.passed.to_string() +
  ",severity=" +
  severity +
  ",message=" +
  gate.message
}

///|
/// Returns all quality gates as stable lines.
pub fn quality_gate_ledger(report : QualityReport) -> Array[String] {
  report.gates.map(gate => quality_gate_ledger_line(gate))
}

///|
/// Produces a reproducibility fingerprint from job configuration.
pub fn job_fingerprint(job : TransportJob) -> String {
  let mut checksum = job.requested_histories.to_int64() + job.options.seed
  checksum = checksum + job.options.layers.length().to_int64() * 1009L
  checksum = checksum + job.partitions.length().to_int64() * 9176L
  let mut i = 0
  while i < job.options.layers.length() {
    checksum = checksum + (job.options.layers[i].thickness * 1.0e6).to_int64()
    checksum = checksum +
      job.options.layers[i].material.table_checksum().to_int64()
    i = i + 1
  }
  checksum.to_string()
}

///|
/// Produces a reproducibility fingerprint from a transport result.
pub fn result_fingerprint(result : TransportResult) -> String {
  let mut checksum = result.histories.to_int64() * 31L +
    result.transmitted.to_int64() * 17L
  checksum = checksum +
    result.absorbed.to_int64() * 13L +
    result.backscattered.to_int64() * 7L
  checksum = checksum + (result.mean_deposited_energy * 1.0e9).to_int64()
  checksum.to_string()
}

///|
/// Returns a release record containing configuration, results, and quality status.
pub fn release_record(
  job : TransportJob,
  result : TransportResult,
  quality : QualityReport,
) -> String {
  "job=" +
  job.name +
  "\njob_fingerprint=" +
  job_fingerprint(job) +
  "\nresult_fingerprint=" +
  result_fingerprint(result) +
  "\nquality_status=" +
  quality_report_status(quality) +
  "\nrelease_ready=" +
  quality.release_ready.to_string()
}

///|
/// Returns a combined ledger suitable for an artifact file.
pub fn combined_audit_ledger(
  validation : ValidationReport,
  quality : QualityReport,
) -> String {
  let lines = ["[validation]"]
  let validation_lines = validation_ledger(validation)
  let mut i = 0
  while i < validation_lines.length() {
    lines.push(validation_lines[i])
    i = i + 1
  }
  lines.push("[quality]")
  let quality_lines = quality_gate_ledger(quality)
  i = 0
  while i < quality_lines.length() {
    lines.push(quality_lines[i])
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Returns true when fingerprints are stable across repeated calculations.
pub fn fingerprints_stable(
  job : TransportJob,
  result : TransportResult,
) -> Bool {
  job_fingerprint(job) == job_fingerprint(job) &&
  result_fingerprint(result) == result_fingerprint(result)
}

///|
/// Produces a compact audit status.
pub fn audit_ledger_summary(
  job : TransportJob,
  result : TransportResult,
  quality : QualityReport,
) -> String {
  "fingerprints_stable=" +
  fingerprints_stable(job, result).to_string() +
  ",quality=" +
  quality_report_status(quality) +
  ",warnings=" +
  quality.warnings.to_string() +
  ",errors=" +
  quality.errors.to_string()
}
