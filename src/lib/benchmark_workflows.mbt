// Deterministic benchmark fixtures and performance-report composition.

///|
/// Creates a benchmark measurement from a completed result.
pub fn benchmark_measurement(
  name : String,
  result : TransportResult,
  elapsed_millis : Double,
) -> BenchmarkMeasurement {
  let elapsed = elapsed_millis.max(0.0)
  {
    name,
    histories: result.histories,
    elapsed_millis: elapsed,
    histories_per_second: if elapsed <= 0.0 {
      0.0
    } else {
      result.histories.to_double() * 1000.0 / elapsed
    },
    transmission_fraction: result.transmission_fraction,
    transmission_sem: result.transmission_sem,
  }
}

///|
/// Creates a benchmark report for a result collection.
pub fn make_benchmark_report(
  toolchain : String,
  results : Array[TransportResult],
  elapsed_millis : Array[Double],
) -> BenchmarkReport {
  let measurements = []
  let mut i = 0
  while i < results.length() {
    let elapsed = if i < elapsed_millis.length() {
      elapsed_millis[i]
    } else {
      0.0
    }
    measurements.push(
      benchmark_measurement("case-" + i.to_string(), results[i], elapsed),
    )
    i = i + 1
  }
  { toolchain, measurements }
}

///|
/// Returns a throughput-weighted mean across benchmark cases.
pub fn benchmark_mean_throughput(report : BenchmarkReport) -> Double {
  array_mean(
    report.measurements.map(measurement => measurement.histories_per_second),
  )
}

///|
/// Returns the fastest benchmark case.
pub fn benchmark_fastest(report : BenchmarkReport) -> BenchmarkMeasurement? {
  if report.measurements.length() == 0 {
    return None
  }
  let mut best = report.measurements[0]
  let mut i = 1
  while i < report.measurements.length() {
    if report.measurements[i].histories_per_second > best.histories_per_second {
      best = report.measurements[i]
    }
    i = i + 1
  }
  Some(best)
}

///|
/// Computes a throughput regression between two benchmark reports.
pub fn benchmark_throughput_ratio(
  first : BenchmarkReport,
  second : BenchmarkReport,
) -> Double {
  safe_ratio(
    benchmark_mean_throughput(second),
    benchmark_mean_throughput(first),
  )
}

///|
/// Returns whether a benchmark remains within a relative performance budget.
pub fn benchmark_budget_passes(
  baseline : BenchmarkReport,
  current : BenchmarkReport,
  maximum_slowdown : Double,
) -> Bool {
  benchmark_throughput_ratio(baseline, current) >=
  1.0 / (1.0 + maximum_slowdown.abs())
}

///|
/// Produces a benchmark quality gate.
pub fn benchmark_quality_gate(
  baseline : BenchmarkReport,
  current : BenchmarkReport,
  maximum_slowdown : Double,
) -> QualityGate {
  let passed = benchmark_budget_passes(baseline, current, maximum_slowdown)
  make_quality_gate(
    "benchmark-budget",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Warning
    },
    "throughput_ratio=" +
    benchmark_throughput_ratio(baseline, current).to_string(),
  )
}

///|
/// Returns benchmark measurements in a stable CSV-like ledger.
pub fn benchmark_ledger(report : BenchmarkReport) -> Array[String] {
  report.measurements.map(measurement => {
    measurement.name +
    ",histories=" +
    measurement.histories.to_string() +
    ",elapsed_ms=" +
    measurement.elapsed_millis.to_string() +
    ",throughput=" +
    measurement.histories_per_second.to_string() +
    ",sem=" +
    measurement.transmission_sem.to_string()
  })
}

///|
/// Creates a benchmark result from an analytic transport estimate.
pub fn analytic_benchmark_case(
  name : String,
  options : TransportOptions,
  elapsed_millis : Double,
) -> BenchmarkMeasurement {
  benchmark_measurement(name, run_transport(options), elapsed_millis)
}

///|
/// Produces a compact benchmark summary.
pub fn benchmark_summary(report : BenchmarkReport) -> String {
  let fastest = match benchmark_fastest(report) {
    Some(measurement) => measurement.name
    None => "none"
  }
  "toolchain=" +
  report.toolchain +
  ",cases=" +
  report.measurements.length().to_string() +
  ",mean_histories_per_second=" +
  benchmark_mean_throughput(report).to_string() +
  ",fastest=" +
  fastest
}
