// Replicate comparison reports and variance-review helpers.

///|
/// Returns transmission values from replicate results.
pub fn replicate_transmissions(summary : ReplicateSummary) -> Array[Double] {
  summary.replicates.map(replicate => replicate.result.transmission_fraction)
}

///|
/// Returns deposition values from replicate results.
pub fn replicate_depositions(summary : ReplicateSummary) -> Array[Double] {
  summary.replicates.map(replicate => replicate.result.mean_deposited_energy)
}

///|
/// Returns the transmission confidence interval over replicates.
pub fn replicate_transmission_interval(
  summary : ReplicateSummary,
) -> ConfidenceInterval {
  summary.transmission_statistics.confidence_interval()
}

///|
/// Returns the deposition confidence interval over replicates.
pub fn replicate_deposition_interval(
  summary : ReplicateSummary,
) -> ConfidenceInterval {
  summary.deposition_statistics.confidence_interval()
}

///|
/// Computes the between-replicate relative spread.
pub fn replicate_relative_spread(summary : ReplicateSummary) -> Double {
  safe_ratio(
    summary.transmission_statistics.standard_deviation(),
    summary.transmission_statistics.mean().abs(),
  )
}

///|
/// Returns the best replicate by minimum transmission SEM.
pub fn best_replicate(summary : ReplicateSummary) -> ReplicateResult? {
  if summary.replicates.length() == 0 {
    return None
  }
  let mut best = summary.replicates[0]
  let mut i = 1
  while i < summary.replicates.length() {
    if summary.replicates[i].result.transmission_sem <
      best.result.transmission_sem {
      best = summary.replicates[i]
    }
    i = i + 1
  }
  Some(best)
}

///|
/// Creates a replicate convergence gate.
pub fn replicate_convergence_gate(
  summary : ReplicateSummary,
  sem_limit : Double,
) -> QualityGate {
  let passed = summary.converged &&
    summary.transmission_statistics.standard_error() <= sem_limit.abs()
  make_quality_gate(
    "replicate-summary",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Warning
    },
    "relative_spread=" + replicate_relative_spread(summary).to_string(),
  )
}

///|
/// Serializes replicate values as a stable table.
pub fn replicate_report_csv(summary : ReplicateSummary) -> String {
  let lines = ["index,seed,histories,transmission,sem,deposition"]
  let mut i = 0
  while i < summary.replicates.length() {
    let replicate = summary.replicates[i]
    lines.push(
      replicate.index.to_string() +
      "," +
      replicate.seed.to_string() +
      "," +
      replicate.result.histories.to_string() +
      "," +
      replicate.result.transmission_fraction.to_string() +
      "," +
      replicate.result.transmission_sem.to_string() +
      "," +
      replicate.result.mean_deposited_energy.to_string(),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Produces a compact replicate report summary.
pub fn replicate_report_summary(summary : ReplicateSummary) -> String {
  "replicates=" +
  summary.replicates.length().to_string() +
  ",transmission_mean=" +
  summary.transmission_statistics.mean().to_string() +
  ",transmission_sem=" +
  summary.transmission_statistics.standard_error().to_string() +
  ",deposition_mean=" +
  summary.deposition_statistics.mean().to_string() +
  ",converged=" +
  summary.converged.to_string()
}
