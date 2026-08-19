// Detector calibration checks, peak fitting, and response acceptance rules.

///|
/// Fits a detector calibration from equally spaced reference channels.
pub fn fit_uniform_detector_calibration(
  first_channel : Double,
  channel_step : Double,
  reference_energies : Array[Double],
  uncertainty : Double,
) -> CalibrationResult {
  let channels = []
  let mut i = 0
  while i < reference_energies.length() {
    channels.push(first_channel + channel_step * i.to_double())
    i = i + 1
  }
  fit_detector_energy_scale(
    channels,
    reference_energies,
    Array::make(reference_energies.length(), uncertainty.abs()),
  )
}

///|
/// Computes the calibrated center of a spectrum bin.
pub fn calibrated_bin_center(
  bin : SpectrumBin,
  calibration : CalibrationResult,
) -> Double {
  (
    detector_channel_energy(calibration, bin.lower_mev) +
    detector_channel_energy(calibration, bin.upper_mev)
  ) *
  0.5
}

///|
/// Returns a calibrated spectrum profile.
pub fn calibrated_spectrum_profile(
  spectrum : BinnedSpectrum,
  calibration : CalibrationResult,
) -> Array[(Double, Double)] {
  spectrum.bins.map(bin => (calibrated_bin_center(bin, calibration), bin.counts))
}

///|
/// Estimates the centroid of a peak in a calibrated profile.
pub fn calibrated_peak_centroid(
  profile : Array[(Double, Double)],
  minimum_counts : Double,
) -> Double {
  let selected = profile.filter(point => point.1 >= minimum_counts.max(0.0))
  let total = selected.fold(init=0.0, (sum, point) => sum + point.1)
  if total <= 0.0 {
    0.0
  } else {
    selected.fold(init=0.0, (sum, point) => sum + point.0 * point.1) / total
  }
}

///|
/// Computes the centroid residual against a known line.
pub fn peak_centroid_residual(
  centroid_mev : Double,
  reference_mev : Double,
) -> Double {
  centroid_mev - reference_mev
}

///|
/// Returns a calibration acceptance gate.
pub fn detector_calibration_gate(
  result : CalibrationResult,
  relative_limit : Double,
) -> QualityGate {
  let passed = result.model.valid &&
    result.maximum_relative_error <= relative_limit.abs()
  make_quality_gate(
    "detector-calibration",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    calibration_summary(result),
  )
}

///|
/// Computes a background-corrected region-of-interest rate.
pub fn roi_net_rate(summary : CountSummary) -> Double {
  safe_ratio(summary.net_counts.max(0.0), summary.live_time_seconds)
}

///|
/// Computes a minimum detectable activity from a count budget.
pub fn minimum_detectable_activity_for_roi(
  summary : CountSummary,
  efficiency : Double,
  duration_seconds : Double,
  confidence_multiplier : Double,
) -> Double {
  let minimum_counts = spectrum_detection_limit(
    summary.background_counts,
    confidence_multiplier,
  )
  safe_ratio(minimum_counts, efficiency.max(0.0) * duration_seconds.max(0.0))
}

///|
/// Returns whether a detector spectrum has a usable live-time record.
pub fn detector_live_time_gate(spectrum : BinnedSpectrum) -> QualityGate {
  let passed = spectrum.live_time_seconds > 0.0 &&
    spectrum.real_time_seconds >= spectrum.live_time_seconds
  make_quality_gate(
    "detector-live-time",
    passed,
    AuditSeverity::Error,
    "live_time=" + spectrum.live_time_seconds.to_string(),
  )
}

///|
/// Produces a detector calibration summary.
pub fn detector_calibration_summary(
  result : CalibrationResult,
  spectrum : BinnedSpectrum,
) -> String {
  "calibration=" +
  calibration_summary(result) +
  "\nspectrum=" +
  detector_spectrum_summary(spectrum)
}
