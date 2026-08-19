// Protection-planning utilities for source operation and shielding review.

///|
/// Converts a source rate to an annual operating dose.
pub fn annual_source_dose(
  dose_rate_gy_per_hour : Double,
  hours_per_day : Double,
  operating_days : Int,
  occupancy : Double,
) -> Double {
  dose_rate_gy_per_hour.max(0.0) *
  hours_per_day.max(0.0) *
  operating_days.max(0).to_double() *
  clamp_probability(occupancy)
}

///|
/// Returns the allowable operating hours for an annual dose limit.
pub fn allowable_operating_hours(
  annual_limit_gy : Double,
  dose_rate_gy_per_hour : Double,
  occupancy : Double,
) -> Double {
  safe_ratio(
    annual_limit_gy.max(0.0),
    dose_rate_gy_per_hour.max(0.0) * clamp_probability(occupancy),
  )
}

///|
/// Computes an occupancy-adjusted exposure report.
pub fn occupancy_adjusted_report(
  report : ExposureReport,
  occupancy : Double,
) -> ExposureReport {
  let factor = clamp_probability(occupancy)
  {
    ..report,
    shielded_dose_gy: report.shielded_dose_gy * factor,
    annualized_dose_gy: report.annualized_dose_gy * factor,
    within_limit: report.annualized_dose_gy * factor <=
    report.limit.annual_limit_gy,
  }
}

///|
/// Computes the warning threshold attached to a protection limit.
pub fn protection_warning_level(limit : ProtectionLimit) -> Double {
  limit.annual_limit_gy.max(0.0) * clamp_probability(limit.warning_fraction)
}

///|
/// Returns a protection status string for an annualized dose.
pub fn protection_status(dose_gy : Double, limit : ProtectionLimit) -> String {
  if dose_gy > limit.annual_limit_gy {
    "over-limit"
  } else if dose_gy > protection_warning_level(limit) {
    "warning"
  } else {
    "normal"
  }
}

///|
/// Computes the transmission required to meet a dose limit.
pub fn transmission_for_annual_limit(
  unshielded_dose_gy : Double,
  annual_limit_gy : Double,
  occupancy : Double,
) -> Double {
  let adjusted_limit = annual_limit_gy.max(0.0) /
    clamp_probability(occupancy).max(1.0e-12)
  safe_ratio(adjusted_limit, unshielded_dose_gy.max(1.0e-30)).min(1.0)
}

///|
/// Computes a conservative thickness using an annual dose target.
pub fn thickness_for_annual_limit(
  material : Material,
  energy_mev : Double,
  unshielded_dose_gy : Double,
  annual_limit_gy : Double,
  occupancy : Double,
) -> Double {
  required_material_thickness(
    material,
    energy_mev,
    transmission_for_annual_limit(
      unshielded_dose_gy, annual_limit_gy, occupancy,
    ),
  )
}

///|
/// Computes heat deposition from a source spectrum after shielding.
pub fn source_heat_load(
  scheme : DecayScheme,
  activity_bq : Double,
  layers : Array[ShieldingLayer],
  energy_mev : Double,
  efficiency : Double,
) -> Double {
  let emitted = emitted_photon_rate(activity_bq, scheme)
  let transmission = LayerStack::from_layers(layers).analytic_transmission(
    energy_mev,
  )
  absorbed_power_watts(
    energy_mev * (1.0 - transmission).max(0.0) * efficiency.max(0.0),
    emitted,
  )
}

///|
/// Computes a thermal safety margin against a heat limit.
pub fn thermal_margin(heat_watts : Double, maximum_watts : Double) -> Double {
  maximum_watts.max(0.0) - heat_watts.max(0.0)
}

///|
/// Converts heat into a steady-state temperature rise.
pub fn steady_state_temperature_rise(
  heat_watts : Double,
  thermal_resistance_k_per_w : Double,
) -> Double {
  heat_watts.max(0.0) * thermal_resistance_k_per_w.max(0.0)
}

///|
/// Computes a time-dependent thermal response for a source schedule.
pub fn thermal_response_series(
  source : TimeDoseSeries,
  thermal_resistance_k_per_w : Double,
  samples : Int,
) -> TimeDoseSeries {
  let smoothed = resample_time_series(
    source,
    if source.points.length() == 0 {
      0.0
    } else {
      source.points[0].time_seconds
    },
    if source.points.length() == 0 {
      0.0
    } else {
      source.points[source.points.length() - 1].time_seconds
    },
    samples,
  )
  let points = smoothed.map(point => {
    ..point,
    value: steady_state_temperature_rise(
      point.value,
      thermal_resistance_k_per_w,
    ),
  })
  make_time_dose_series(points)
}

///|
/// Returns the maximum dose rate in an exposure series.
pub fn maximum_dose_rate(series : TimeDoseSeries) -> Double {
  series.peak.max(0.0)
}

///|
/// Computes a duty-cycle average dose rate.
pub fn duty_cycle_average(
  series : TimeDoseSeries,
  window : TimeWindow,
) -> Double {
  safe_ratio(integrate_time_window(series, window), window.duration())
}

///|
/// Builds a protection checklist from exposure and thermal reports.
pub fn protection_checklist(
  exposure : ExposureReport,
  heat_watts : Double,
  heat_limit_watts : Double,
) -> Array[QualityGate] {
  [
    make_quality_gate(
      "dose-limit",
      exposure.within_limit,
      AuditSeverity::Error,
      protection_status(exposure.annualized_dose_gy, exposure.limit),
    ),
    make_quality_gate(
      "thermal-limit",
      heat_watts <= heat_limit_watts,
      AuditSeverity::Error,
      "heat=" + heat_watts.to_string(),
    ),
    make_quality_gate(
      "warning-level",
      exposure.annualized_dose_gy <= protection_warning_level(exposure.limit),
      AuditSeverity::Warning,
      "warning threshold review",
    ),
  ]
}

///|
/// Produces a compact protection report summary.
pub fn protection_summary(
  report : ExposureReport,
  heat_watts : Double,
  heat_limit_watts : Double,
) -> String {
  "scenario=" +
  report.scenario_name +
  ",dose_status=" +
  protection_status(report.annualized_dose_gy, report.limit) +
  ",heat_margin=" +
  thermal_margin(heat_watts, heat_limit_watts).to_string()
}
