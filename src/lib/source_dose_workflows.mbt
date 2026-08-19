// Source-to-dose workflow helpers for operational planning.

///|
/// Computes dose rate from a source decay scheme and a shielding stack.
pub fn scheme_dose_rate(
  scheme : DecayScheme,
  activity_bq : Double,
  material : Material,
  layers : Array[ShieldingLayer],
  distance_cm : Double,
) -> Double {
  let spectrum = decay_scheme_spectrum(scheme)
  let transmission = spectrum_weighted_transmission(layers, spectrum)
  let mean_energy = decay_scheme_mean_energy(scheme)
  let fluence = inverse_square_fluence(
    emitted_photon_rate(activity_bq, scheme),
    distance_cm,
  )
  fluence_rate_to_dose_rate(fluence * transmission, material, mean_energy)
}

///|
/// Computes unshielded and shielded rate pairs for a source scenario.
pub fn scheme_rate_pair(
  scheme : DecayScheme,
  activity_bq : Double,
  material : Material,
  layers : Array[ShieldingLayer],
  distance_cm : Double,
) -> (Double, Double) {
  let rate = scheme_dose_rate(scheme, activity_bq, material, [], distance_cm)
  let shielded = scheme_dose_rate(
    scheme, activity_bq, material, layers, distance_cm,
  )
  (rate, shielded)
}

///|
/// Returns a time series of dose rate for decaying activity.
pub fn scheme_dose_series(
  scheme : DecayScheme,
  initial_activity_bq : Double,
  material : Material,
  layers : Array[ShieldingLayer],
  distance_cm : Double,
  window : TimeWindow,
  samples : Int,
) -> TimeDoseSeries {
  let times = uniform_grid(window.start_seconds, window.end_seconds, samples)
  let points = []
  let mut i = 0
  while i < times.length() {
    let activity = activity_at(
      initial_activity_bq,
      scheme.half_life_seconds,
      times[i],
    )
    points.push({
      time_seconds: times[i],
      value: scheme_dose_rate(scheme, activity, material, layers, distance_cm),
      uncertainty: 0.0,
    })
    i = i + 1
  }
  make_time_dose_series(points)
}

///|
/// Returns the integrated dose from a decaying source over a window.
pub fn integrated_scheme_dose(
  scheme : DecayScheme,
  initial_activity_bq : Double,
  material : Material,
  layers : Array[ShieldingLayer],
  distance_cm : Double,
  window : TimeWindow,
) -> Double {
  let series = scheme_dose_series(
    scheme, initial_activity_bq, material, layers, distance_cm, window, 64,
  )
  series.integral / 3600.0
}

///|
/// Computes the shielding reduction of a source dose rate.
pub fn scheme_dose_reduction(
  scheme : DecayScheme,
  activity_bq : Double,
  material : Material,
  layers : Array[ShieldingLayer],
  distance_cm : Double,
) -> Double {
  let (unshielded, shielded) = scheme_rate_pair(
    scheme, activity_bq, material, layers, distance_cm,
  )
  if unshielded <= 0.0 {
    0.0
  } else {
    clamp_probability(1.0 - shielded / unshielded)
  }
}

///|
/// Returns an exposure report from a decay scheme and operating schedule.
pub fn scheme_exposure_report(
  scheme : DecayScheme,
  activity_bq : Double,
  material : Material,
  scenario : DoseScenario,
  limit : ProtectionLimit,
) -> ExposureReport {
  let unshielded = scheme_dose_rate(
      scheme,
      activity_bq,
      material,
      [],
      scenario.distance_cm,
    ) *
    scenario.duration_seconds /
    3600.0
  let shielded = scheme_dose_rate(
      scheme,
      activity_bq,
      material,
      scenario.layers,
      scenario.distance_cm,
    ) *
    scenario.duration_seconds /
    3600.0
  let annualized = shielded * scenario.occupancy
  {
    scenario_name: scenario.name,
    unshielded_dose_gy: unshielded,
    shielded_dose_gy: shielded,
    reduction_fraction: if unshielded <= 0.0 {
      0.0
    } else {
      1.0 - shielded / unshielded
    },
    annualized_dose_gy: annualized,
    limit,
    within_limit: annualized <= limit.annual_limit_gy,
  }
}

///|
/// Builds source, dose, and protection quality gates.
pub fn scheme_quality_report(
  scheme : DecayScheme,
  pulses : Array[SourcePulse],
  exposure : ExposureReport,
) -> QualityReport {
  let source_report = source_quality_report(scheme, pulses)
  let gates = source_report.gates.copy()
  gates.push(
    make_quality_gate(
      "exposure-limit",
      exposure.within_limit,
      if exposure.within_limit {
        AuditSeverity::Info
      } else {
        AuditSeverity::Error
      },
      protection_status(exposure.annualized_dose_gy, exposure.limit),
    ),
  )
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
/// Produces a compact source-dose status.
pub fn source_dose_workflow_summary(
  scheme : DecayScheme,
  exposure : ExposureReport,
) -> String {
  "nuclide=" +
  scheme.nuclide +
  ",shielded_dose=" +
  exposure.shielded_dose_gy.to_string() +
  ",annualized_dose=" +
  exposure.annualized_dose_gy.to_string() +
  ",status=" +
  protection_status(exposure.annualized_dose_gy, exposure.limit)
}
