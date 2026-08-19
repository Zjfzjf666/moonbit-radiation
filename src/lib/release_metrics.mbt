// Release metrics and traceability helpers for acceptance artifacts.

///|
/// Computes a normalized completion metric from a job summary.
pub fn completion_metric(summary : JobSummary) -> Double {
  if summary.requested_histories <= 0 {
    0.0
  } else {
    summary.completed_histories.to_double() /
    summary.requested_histories.to_double()
  }
}

///|
/// Computes an uncertainty-normalized transmission quality metric.
pub fn transmission_quality_metric(result : TransportResult) -> Double {
  let mean = result.transmission_fraction.abs().max(1.0e-12)
  1.0 / (1.0 + result.transmission_sem / mean)
}

///|
/// Computes a combined production score.
pub fn production_quality_metric(
  summary : JobSummary,
  result : TransportResult,
  quality : QualityReport,
) -> Double {
  let factor = if quality.release_ready { 1.0 } else { 0.0 }
  completion_metric(summary) * transmission_quality_metric(result) * factor
}

///|
/// Returns whether a result is useful for downstream dose calculations.
pub fn result_usable_for_dose(result : TransportResult) -> Bool {
  result_probability_bounds(result) &&
  result.histories > 0 &&
  result.mean_deposited_energy >= 0.0
}

///|
/// Returns a gate for downstream dose readiness.
pub fn dose_readiness_gate(result : TransportResult) -> QualityGate {
  let passed = result_usable_for_dose(result)
  make_quality_gate(
    "dose-readiness",
    passed,
    AuditSeverity::Error,
    "histories=" + result.histories.to_string(),
  )
}

///|
/// Returns a gate for reproducible job completion.
pub fn reproducibility_gate(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> QualityGate {
  let passed = checkpoint_complete(checkpoint, job) &&
    checkpoint.completed_histories == job.partitioned_histories()
  make_quality_gate(
    "reproducibility",
    passed,
    AuditSeverity::Error,
    "checkpoint=" + checkpoint.status,
  )
}

///|
/// Builds a compact acceptance report.
pub fn acceptance_report(
  job : TransportJob,
  result : TransportResult,
  quality : QualityReport,
  checkpoint : CheckpointState,
) -> String {
  "job=" +
  job.name +
  "\nquality_metric=" +
  production_quality_metric(make_job_summary(job, result, 0.0), result, quality).to_string() +
  "\ncheckpoint_complete=" +
  checkpoint_complete(checkpoint, job).to_string() +
  "\ndose_ready=" +
  result_usable_for_dose(result).to_string()
}

///|
/// Returns a stable run tag from major inputs.
pub fn run_tag(job : TransportJob, result : TransportResult) -> String {
  job_fingerprint(job) + "-" + result_fingerprint(result)
}
