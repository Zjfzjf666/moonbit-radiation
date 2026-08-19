// Extended source metrics for operational planning.

///|
/// Returns the source energy rate.
pub fn source_energy_rate(scheme : DecayScheme, activity_bq : Double) -> Double {
  emitted_photon_rate(activity_bq, scheme) * decay_scheme_mean_energy(scheme)
}

///|
/// Returns the source line count.
pub fn source_line_count(scheme : DecayScheme) -> Int {
  scheme.lines.length()
}

///|
/// Returns the source mean line intensity.
pub fn source_mean_intensity(scheme : DecayScheme) -> Double {
  array_mean(scheme.lines.map(line => line.intensity))
}

///|
/// Returns the source energy range.
pub fn source_energy_range(scheme : DecayScheme) -> (Double, Double) {
  (
    array_minimum(scheme.lines.map(line => line.energy_mev)),
    array_maximum(scheme.lines.map(line => line.energy_mev)),
  )
}

///|
/// Returns a source branching margin.
pub fn source_branching_margin(
  scheme : DecayScheme,
  maximum : Double,
) -> Double {
  maximum - scheme.branching_factor
}

///|
/// Returns a source intensity margin.
pub fn source_intensity_margin(
  scheme : DecayScheme,
  maximum : Double,
) -> Double {
  maximum - source_line_intensity(scheme)
}

///|
/// Returns a source line-count gate.
pub fn source_line_count_gate(
  scheme : DecayScheme,
  maximum : Int,
) -> QualityGate {
  make_quality_gate(
    "source-line-count",
    source_line_count(scheme) <= maximum,
    AuditSeverity::Warning,
    "lines=" + source_line_count(scheme).to_string(),
  )
}

///|
/// Returns a source energy gate.
pub fn source_energy_gate(scheme : DecayScheme) -> QualityGate {
  make_quality_gate(
    "source-energy",
    decay_scheme_physical(scheme),
    AuditSeverity::Error,
    scheme.nuclide,
  )
}

///|
/// Returns a source rate estimate for a schedule.
pub fn scheduled_source_rate(
  scheme : DecayScheme,
  pulses : Array[SourcePulse],
) -> Double {
  source_energy_rate(
    scheme,
    safe_ratio(
      total_pulse_histories(pulses),
      pulses.fold(init=0.0, (total, pulse) => total + pulse.duration_seconds),
    ),
  )
}

///|
/// Returns an average pulse activity.
pub fn average_pulse_activity(pulses : Array[SourcePulse]) -> Double {
  safe_ratio(
    pulses.fold(init=0.0, (total, pulse) => total + pulse.activity_bq),
    pulses.length().to_double(),
  )
}

///|
/// Returns a source activity gate.
pub fn source_activity_gate(
  pulses : Array[SourcePulse],
  maximum : Double,
) -> QualityGate {
  metric_limit_gate(
    "source-activity",
    average_pulse_activity(pulses),
    maximum,
    AuditSeverity::Warning,
  )
}

///|
/// Builds an extended source metrics report.
pub fn source_metrics_report(
  scheme : DecayScheme,
  pulses : Array[SourcePulse],
  maximum_lines : Int,
  maximum_activity : Double,
) -> QualityReport {
  let gates = [
    source_energy_gate(scheme),
    source_line_count_gate(scheme, maximum_lines),
    source_activity_gate(pulses, maximum_activity),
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
/// Produces a source metrics summary.
pub fn source_metrics_extended_summary(
  scheme : DecayScheme,
  pulses : Array[SourcePulse],
) -> String {
  let (minimum, maximum) = source_energy_range(scheme)
  "nuclide=" +
  scheme.nuclide +
  ",energy_range=" +
  minimum.to_string() +
  ":" +
  maximum.to_string() +
  ",energy_rate=" +
  source_energy_rate(scheme, average_pulse_activity(pulses)).to_string() +
  ",pulses=" +
  pulses.length().to_string()
}
