// Acceptance metrics connecting benchmarks, validation, and release gates.

///|
/// Computes a benchmark-normalized score.
pub fn benchmark_normalized_score(
  report : BenchmarkReport,
  reference_throughput : Double,
) -> Double {
  safe_ratio(
    benchmark_mean_throughput(report),
    reference_throughput.max(1.0e-12),
  )
}

///|
/// Computes a validation confidence score.
pub fn validation_confidence(report : ValidationReport) -> Double {
  safe_ratio(report.passed.to_double(), report.cases.length().to_double()) *
  (1.0 / (1.0 + report.maximum_relative_error.abs()))
}

///|
/// Computes a combined acceptance score.
pub fn acceptance_score(
  validation : ValidationReport,
  quality : QualityReport,
  benchmark : BenchmarkReport,
  reference_throughput : Double,
) -> Double {
  validation_confidence(validation) *
  quality_pass_fraction(quality) *
  benchmark_normalized_score(benchmark, reference_throughput)
}

///|
/// Creates an acceptance gate from a minimum score.
pub fn acceptance_score_gate(
  validation : ValidationReport,
  quality : QualityReport,
  benchmark : BenchmarkReport,
  reference_throughput : Double,
  minimum_score : Double,
) -> QualityGate {
  let score = acceptance_score(
    validation, quality, benchmark, reference_throughput,
  )
  make_quality_gate(
    "acceptance-score",
    score >= minimum_score,
    if score >= minimum_score {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "score=" + score.to_string(),
  )
}

///|
/// Computes a normalized error budget from validation and transmission SEM.
pub fn combined_error_budget(
  validation : ValidationReport,
  result : TransportResult,
) -> Double {
  validation.maximum_relative_error + result.transmission_sem.abs()
}

///|
/// Creates an error-budget gate.
pub fn combined_error_budget_gate(
  validation : ValidationReport,
  result : TransportResult,
  maximum_budget : Double,
) -> QualityGate {
  let budget = combined_error_budget(validation, result)
  make_quality_gate(
    "error-budget",
    budget <= maximum_budget.abs(),
    AuditSeverity::Error,
    "budget=" + budget.to_string(),
  )
}

///|
/// Builds acceptance gates for a complete run.
pub fn acceptance_metrics_report(
  validation : ValidationReport,
  quality : QualityReport,
  benchmark : BenchmarkReport,
  result : TransportResult,
  reference_throughput : Double,
  minimum_score : Double,
  maximum_error_budget : Double,
) -> QualityReport {
  let gates = [
    acceptance_score_gate(
      validation, quality, benchmark, reference_throughput, minimum_score,
    ),
    combined_error_budget_gate(validation, result, maximum_error_budget),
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
/// Produces a compact acceptance metrics summary.
pub fn acceptance_metrics_summary(
  validation : ValidationReport,
  quality : QualityReport,
  benchmark : BenchmarkReport,
  reference_throughput : Double,
) -> String {
  "score=" +
  acceptance_score(validation, quality, benchmark, reference_throughput).to_string() +
  ",validation_confidence=" +
  validation_confidence(validation).to_string() +
  ",benchmark_ratio=" +
  benchmark_normalized_score(benchmark, reference_throughput).to_string()
}
