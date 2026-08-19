// Detector acceptance workflow combining calibration, spectrum, and MDA gates.

///|
/// Builds a detector QA report from a calibrated spectrum.
pub fn detector_quality_report(
  detector : DetectorModel,
  material : Material,
  spectrum : BinnedSpectrum,
  calibration : CalibrationResult,
  calibration_limit : Double,
) -> QualityReport {
  let gates = [
    detector_calibration_gate(calibration, calibration_limit),
    detector_live_time_gate(spectrum),
    make_quality_gate(
      "spectrum-quality",
      spectrum_quality_gate(spectrum),
      AuditSeverity::Error,
      detector_spectrum_summary(spectrum),
    ),
    material_maintenance_gate(material),
    make_quality_gate(
      "detector-model",
      detector.valid(),
      AuditSeverity::Error,
      "detector-valid=" + detector.valid().to_string(),
    ),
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
/// Computes the detector response for every line in a source scheme.
pub fn source_detector_response(
  scheme : DecayScheme,
  detector : DetectorModel,
  material : Material,
  distance_cm : Double,
) -> Array[DetectorResponse] {
  scheme.lines.map(line => {
    detector_response(detector, material, line.energy_mev, distance_cm)
  })
}

///|
/// Computes an efficiency-weighted source count rate.
pub fn source_detector_count_rate(
  scheme : DecayScheme,
  activity_bq : Double,
  detector : DetectorModel,
  material : Material,
  distance_cm : Double,
) -> Double {
  let responses = source_detector_response(
    scheme, detector, material, distance_cm,
  )
  let mut rate = 0.0
  let mut i = 0
  while i < responses.length() {
    rate = rate +
      emitted_photon_rate(activity_bq, scheme) *
      scheme.lines[i].intensity *
      responses[i].full_energy_efficiency
    i = i + 1
  }
  rate
}

///|
/// Computes a detector MDA estimate for a source window.
pub fn detector_mda(
  spectrum : BinnedSpectrum,
  window : EnergyWindow,
  efficiency : Double,
  duration_seconds : Double,
  confidence_multiplier : Double,
) -> Double {
  let summary = roi_count_summary(spectrum, window)
  minimum_detectable_activity_for_roi(
    summary, efficiency, duration_seconds, confidence_multiplier,
  )
}

///|
/// Returns a gate for a requested MDA limit.
pub fn detector_mda_gate(
  spectrum : BinnedSpectrum,
  window : EnergyWindow,
  efficiency : Double,
  duration_seconds : Double,
  confidence_multiplier : Double,
  maximum_mda : Double,
) -> QualityGate {
  let observed = detector_mda(
    spectrum, window, efficiency, duration_seconds, confidence_multiplier,
  )
  metric_limit_gate(
    "detector-mda",
    observed,
    maximum_mda,
    AuditSeverity::Warning,
  )
}

///|
/// Produces a detector acceptance summary.
pub fn detector_quality_summary(
  report : QualityReport,
  spectrum : BinnedSpectrum,
) -> String {
  "quality=" +
  quality_report_status(report) +
  ",pass_fraction=" +
  quality_pass_fraction(report).to_string() +
  ",spectrum_rate=" +
  spectrum.rate().to_string()
}
