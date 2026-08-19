// Extended detector ledger exports for audit and downstream analysis.

///|
/// Returns a line for a count summary.
pub fn count_summary_line(summary : CountSummary) -> String {
  summary.gross_counts.to_string() +
  "," +
  summary.background_counts.to_string() +
  "," +
  summary.net_counts.to_string() +
  "," +
  summary.count_rate_per_second.to_string() +
  "," +
  summary.standard_deviation.to_string()
}

///|
/// Returns a detector response ledger.
pub fn response_ledger(responses : Array[DetectorResponse]) -> Array[String] {
  responses.map(response => {
    response.energy_mev.to_string() +
    "," +
    response.full_energy_efficiency.to_string() +
    "," +
    response.resolution_sigma_mev.to_string()
  })
}

///|
/// Computes total efficiency weighted by line intensities.
pub fn weighted_response_efficiency(
  lines : Array[DecayLine],
  responses : Array[DetectorResponse],
) -> Double {
  let mut total = 0.0
  let mut weight = 0.0
  let mut i = 0
  while i < lines.length().min(responses.length()) {
    let intensity = lines[i].intensity.max(0.0)
    total = total + intensity * responses[i].full_energy_efficiency
    weight = weight + intensity
    i = i + 1
  }
  safe_ratio(total, weight)
}

///|
/// Computes a response stability metric over an energy table.
pub fn response_stability(responses : Array[DetectorResponse]) -> Double {
  let values = responses.map(response => response.full_energy_efficiency)
  1.0 / (1.0 + array_variance(values, array_mean(values)).sqrt())
}

///|
/// Creates a detector stability gate.
pub fn response_stability_gate(
  responses : Array[DetectorResponse],
  minimum_stability : Double,
) -> QualityGate {
  let observed = response_stability(responses)
  make_quality_gate(
    "response-stability",
    observed >= minimum_stability,
    AuditSeverity::Warning,
    "stability=" + observed.to_string(),
  )
}

///|
/// Returns a detector ledger report.
pub fn detector_ledger_report(
  spectrum : BinnedSpectrum,
  responses : Array[DetectorResponse],
  minimum_stability : Double,
) -> QualityReport {
  let gates = [
    detector_live_time_gate(spectrum),
    response_stability_gate(responses, minimum_stability),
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
/// Produces a compact detector ledger summary.
pub fn detector_ledger_summary(
  spectrum : BinnedSpectrum,
  responses : Array[DetectorResponse],
) -> String {
  "counts=" +
  spectrum.total_counts().to_string() +
  ",responses=" +
  responses.length().to_string() +
  ",stability=" +
  response_stability(responses).to_string()
}
