// Extended quality metrics for release decisions and trend monitoring.

///|
/// Computes a weighted release score from gate fractions and uncertainty.
pub fn release_score(report : QualityReport, uncertainty : Double) -> Double {
  let factor = if report.release_ready { 1.0 } else { 0.0 }
  quality_pass_fraction(report) * (1.0 / (1.0 + uncertainty.abs())) * factor
}

///|
/// Computes the fraction of non-error gates.
pub fn non_error_gate_fraction(report : QualityReport) -> Double {
  let mut count = 0
  let mut i = 0
  while i < report.gates.length() {
    if report.gates[i].severity != AuditSeverity::Error {
      count = count + 1
    }
    i = i + 1
  }
  safe_ratio(count.to_double(), report.gates.length().to_double())
}

///|
/// Computes a quality debt count from failed gates.
pub fn quality_debt(report : QualityReport) -> Int {
  let mut debt = 0
  let mut i = 0
  while i < report.gates.length() {
    if !report.gates[i].passed {
      let penalty = if report.gates[i].severity == AuditSeverity::Error {
        2
      } else {
        1
      }
      debt = debt + penalty
    }
    i = i + 1
  }
  debt
}

///|
/// Returns a gate that prevents release when quality debt is too high.
pub fn quality_debt_gate(
  report : QualityReport,
  maximum_debt : Int,
) -> QualityGate {
  let debt = quality_debt(report)
  make_quality_gate(
    "quality-debt",
    debt <= maximum_debt.max(0),
    AuditSeverity::Error,
    "debt=" + debt.to_string(),
  )
}

///|
/// Computes a metric difference between two reports.
pub fn quality_pass_fraction_delta(
  first : QualityReport,
  second : QualityReport,
) -> Double {
  quality_pass_fraction(second) - quality_pass_fraction(first)
}

///|
/// Returns a dashboard trend gate.
pub fn quality_trend_gate(
  first : QualityReport,
  second : QualityReport,
) -> QualityGate {
  let delta = quality_pass_fraction_delta(first, second)
  make_quality_gate(
    "quality-trend",
    delta >= 0.0,
    AuditSeverity::Warning,
    "delta=" + delta.to_string(),
  )
}

///|
/// Builds a combined metric report.
pub fn extended_quality_report(
  first : QualityReport,
  second : QualityReport,
  uncertainty : Double,
) -> QualityReport {
  let merged = merge_quality_reports(first, second)
  let gates = merged.gates.copy()
  gates.push(quality_debt_gate(merged, 0))
  gates.push(quality_trend_gate(first, second))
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
  let _ = uncertainty
  { gates, passed, errors, warnings, release_ready: passed && errors == 0 }
}

///|
/// Produces a compact extended-quality summary.
pub fn extended_quality_summary(
  report : QualityReport,
  uncertainty : Double,
) -> String {
  "release_score=" +
  release_score(report, uncertainty).to_string() +
  ",pass_fraction=" +
  quality_pass_fraction(report).to_string() +
  ",debt=" +
  quality_debt(report).to_string()
}
