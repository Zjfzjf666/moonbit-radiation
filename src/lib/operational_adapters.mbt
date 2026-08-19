// Small adapters that keep operational policies composable and testable.

///|
/// Returns a source policy label for an activity.
pub fn source_policy_label(activity : Double) -> String {
  if activity > 0.0 {
    "active"
  } else {
    "idle"
  }
}

///|
/// Returns a detector policy label for live time.
pub fn detector_policy_label(live_time_seconds : Double) -> String {
  if live_time_seconds > 0.0 {
    "acquiring"
  } else {
    "offline"
  }
}

///|
/// Returns a field policy label for a maximum score.
pub fn field_policy_label(maximum_score : Double, limit : Double) -> String {
  if maximum_score <= limit {
    "within-limit"
  } else {
    "hotspot-review"
  }
}

///|
/// Returns a job policy label for completion.
pub fn job_policy_label(completed : Int, requested : Int) -> String {
  if completed >= requested {
    "complete"
  } else {
    "in-progress"
  }
}

///|
/// Returns a quality policy label.
pub fn quality_policy_label(report : QualityReport) -> String {
  quality_report_status(report)
}

///|
/// Returns a dose policy label.
pub fn dose_policy_label(report : ExposureReport) -> String {
  protection_status(report.annualized_dose_gy, report.limit)
}

///|
/// Returns a source activity fraction.
pub fn source_activity_fraction(
  activity : Double,
  reference : Double,
) -> Double {
  safe_ratio(activity, reference)
}

///|
/// Returns a detector count fraction.
pub fn detector_count_fraction(counts : Double, reference : Double) -> Double {
  safe_ratio(counts, reference)
}

///|
/// Returns a field score fraction.
pub fn field_score_fraction(score : Double, reference : Double) -> Double {
  safe_ratio(score, reference)
}

///|
/// Returns a job completion fraction.
pub fn job_completion_fraction(completed : Int, requested : Int) -> Double {
  safe_ratio(completed.to_double(), requested.to_double())
}

///|
/// Returns a dose fraction.
pub fn dose_limit_fraction(dose : Double, limit : Double) -> Double {
  safe_ratio(dose, limit)
}

///|
/// Returns a source schedule status.
pub fn source_schedule_status(pulses : Array[SourcePulse]) -> String {
  if pulses.length() > 0 {
    "scheduled"
  } else {
    "empty"
  }
}

///|
/// Returns a detector spectrum status.
pub fn detector_spectrum_status(spectrum : BinnedSpectrum) -> String {
  if spectrum_quality_gate(spectrum) {
    "valid"
  } else {
    "review"
  }
}

///|
/// Returns a field status.
pub fn field_status(mesh : Mesh3D) -> String {
  if field_physical(mesh) {
    "valid"
  } else {
    "review"
  }
}

///|
/// Returns a transport result status.
pub fn transport_result_status(result : TransportResult) -> String {
  if result_probability_bounds(result) {
    "valid"
  } else {
    "review"
  }
}

///|
/// Returns a material status.
pub fn material_status(material : Material) -> String {
  if material_release_safe(material) {
    "valid"
  } else {
    "review"
  }
}

///|
/// Returns a complete operational status line.
pub fn operational_status_line(
  material : Material,
  result : TransportResult,
  mesh : Mesh3D,
  spectrum : BinnedSpectrum,
) -> String {
  "material=" +
  material_status(material) +
  ",transport=" +
  transport_result_status(result) +
  ",field=" +
  field_status(mesh) +
  ",detector=" +
  detector_spectrum_status(spectrum)
}
