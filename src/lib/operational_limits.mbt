// Operational limit calculators used by deployment and review tooling.

///|
/// Returns a safe non-negative activity.
pub fn safe_activity(value : Double) -> Double {
  physical_dose(value)
}

///|
/// Returns a safe non-negative source rate.
pub fn safe_source_rate(value : Double) -> Double {
  physical_dose(value)
}

///|
/// Returns a safe non-negative duration.
pub fn safe_duration(value : Double) -> Double {
  physical_dose(value)
}

///|
/// Returns a safe occupancy fraction.
pub fn safe_occupancy(value : Double) -> Double {
  clamp_probability(value)
}

///|
/// Returns a safe positive distance.
pub fn safe_distance(value : Double) -> Double {
  physical_mass(value)
}

///|
/// Returns a safe positive area.
pub fn safe_area(value : Double) -> Double {
  physical_mass(value)
}

///|
/// Computes a source duty cycle.
pub fn source_duty_cycle(
  active_seconds : Double,
  period_seconds : Double,
) -> Double {
  safe_ratio(safe_duration(active_seconds), safe_duration(period_seconds))
}

///|
/// Computes an occupancy-weighted duty cycle.
pub fn occupied_duty_cycle(
  active_seconds : Double,
  period_seconds : Double,
  occupancy : Double,
) -> Double {
  source_duty_cycle(active_seconds, period_seconds) * safe_occupancy(occupancy)
}

///|
/// Computes an average source rate over a cycle.
pub fn cycle_average_rate(
  rate : Double,
  active_seconds : Double,
  period_seconds : Double,
) -> Double {
  safe_source_rate(rate) * source_duty_cycle(active_seconds, period_seconds)
}

///|
/// Computes a rate margin against an upper bound.
pub fn rate_margin(rate : Double, limit : Double) -> Double {
  limit.max(0.0) - rate.max(0.0)
}

///|
/// Computes a duration margin against an upper bound.
pub fn duration_margin(duration : Double, limit : Double) -> Double {
  limit.max(0.0) - duration.max(0.0)
}

///|
/// Computes a distance safety factor.
pub fn distance_safety_factor(distance : Double, reference : Double) -> Double {
  (distance / reference.max(1.0e-12)).max(0.0)
}

///|
/// Computes an inverse-square safety factor.
pub fn inverse_square_safety_factor(
  distance : Double,
  reference : Double,
) -> Double {
  safe_ratio(reference * reference, distance * distance)
}

///|
/// Computes a shielding safety factor.
pub fn shielding_safety_factor(
  transmission : Double,
  target : Double,
) -> Double {
  safe_ratio(target.max(1.0e-30), transmission.max(1.0e-30))
}

///|
/// Computes a conservative annual dose limit.
pub fn conservative_annual_limit(
  limit : ProtectionLimit,
  margin : Double,
) -> Double {
  limit.annual_limit_gy * (1.0 - clamp_probability(margin))
}

///|
/// Computes a conservative thermal limit.
pub fn conservative_thermal_limit(
  limit_watts : Double,
  margin : Double,
) -> Double {
  limit_watts.max(0.0) * (1.0 - clamp_probability(margin))
}

///|
/// Computes the source rate at a dose limit.
pub fn source_rate_at_dose_limit(
  dose_rate_per_source : Double,
  limit : Double,
) -> Double {
  safe_ratio(limit.max(0.0), dose_rate_per_source.max(0.0))
}

///|
/// Computes the source rate at a heat limit.
pub fn source_rate_at_heat_limit(
  heat_per_source : Double,
  limit : Double,
) -> Double {
  safe_ratio(limit.max(0.0), heat_per_source.max(0.0))
}

///|
/// Computes an activity correction for branching.
pub fn branching_activity(activity : Double, branching : Double) -> Double {
  safe_activity(activity) * branching.max(0.0)
}

///|
/// Computes a half-life corrected activity.
pub fn decayed_activity(
  activity : Double,
  half_life : Double,
  elapsed : Double,
) -> Double {
  activity_at(safe_activity(activity), half_life, safe_duration(elapsed))
}

///|
/// Computes a source pulse utilization.
pub fn pulse_utilization(pulse : SourcePulse, window : TimeWindow) -> Double {
  safe_ratio(pulse.duration_seconds, window.duration())
}

///|
/// Computes the active count in a pulse schedule.
pub fn active_pulse_count(
  pulses : Array[SourcePulse],
  time_seconds : Double,
) -> Int {
  let mut count = 0
  let mut i = 0
  while i < pulses.length() {
    if pulses[i].rate_at(time_seconds) > 0.0 {
      count = count + 1
    }
    i = i + 1
  }
  count
}

///|
/// Computes total pulse histories.
pub fn total_pulse_histories(pulses : Array[SourcePulse]) -> Double {
  pulses.fold(init=0.0, (total, pulse) => total + pulse.histories())
}

///|
/// Computes a source schedule utilization.
pub fn schedule_utilization(
  pulses : Array[SourcePulse],
  window : TimeWindow,
) -> Double {
  safe_ratio(total_pulse_histories(pulses), window.duration())
}

///|
/// Computes an energy fluence margin.
pub fn energy_fluence_margin(observed : Double, limit : Double) -> Double {
  limit.max(0.0) - observed.max(0.0)
}

///|
/// Computes a mass attenuation margin.
pub fn attenuation_margin(observed : Double, minimum : Double) -> Double {
  observed.max(0.0) - minimum.max(0.0)
}

///|
/// Computes a field maximum margin.
pub fn field_maximum_margin(mesh : Mesh3D, limit : Double) -> Double {
  limit.max(0.0) - mesh.maximum().score
}

///|
/// Computes a field occupancy margin.
pub fn field_occupancy_margin(
  mesh : Mesh3D,
  threshold : Double,
  limit : Double,
) -> Double {
  limit.max(0.0) - mesh_fraction_above(mesh, threshold)
}

///|
/// Computes a detector count margin.
pub fn detector_count_margin(counts : Double, minimum : Double) -> Double {
  counts.max(0.0) - minimum.max(0.0)
}

///|
/// Computes a detector live-time margin.
pub fn detector_live_time_margin(
  spectrum : BinnedSpectrum,
  minimum : Double,
) -> Double {
  spectrum.live_time_seconds - minimum.max(0.0)
}

///|
/// Computes a benchmark throughput margin.
pub fn benchmark_throughput_margin(
  report : BenchmarkReport,
  minimum : Double,
) -> Double {
  benchmark_mean_throughput(report) - minimum.max(0.0)
}

///|
/// Computes a validation error margin.
pub fn validation_error_margin(
  report : ValidationReport,
  maximum : Double,
) -> Double {
  maximum.max(0.0) - report.maximum_relative_error
}

///|
/// Computes a release score margin.
pub fn release_score_margin(score : Double, minimum : Double) -> Double {
  score - minimum.max(0.0)
}

///|
/// Returns a gate for any scalar margin.
pub fn scalar_margin_gate(
  name : String,
  margin : Double,
  severity : AuditSeverity,
) -> QualityGate {
  make_quality_gate(
    name,
    margin >= 0.0,
    severity,
    "margin=" + margin.to_string(),
  )
}

///|
/// Creates an operational limits report.
pub fn operational_limits_report(
  mesh : Mesh3D,
  spectrum : BinnedSpectrum,
  report : ValidationReport,
) -> QualityReport {
  let gates = [
    scalar_margin_gate(
      "field-limit",
      field_maximum_margin(mesh, 1.0),
      AuditSeverity::Error,
    ),
    scalar_margin_gate(
      "live-time",
      detector_live_time_margin(spectrum, 0.0),
      AuditSeverity::Warning,
    ),
    scalar_margin_gate(
      "validation-error",
      validation_error_margin(report, 0.05),
      AuditSeverity::Error,
    ),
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
/// Produces an operational limits summary.
pub fn operational_limits_summary(
  mesh : Mesh3D,
  spectrum : BinnedSpectrum,
) -> String {
  "field_margin=" +
  field_maximum_margin(mesh, 1.0).to_string() +
  ",live_time_margin=" +
  detector_live_time_margin(spectrum, 0.0).to_string()
}
