// Engineering report assembly for shielding, dose, and thermal review.

///|
/// Creates a dose report from a source scenario and a transport result.
pub fn scenario_dose_report(
  scenario : DoseScenario,
  result : TransportResult,
  beam_area_cm2 : Double,
) -> DoseReport {
  make_dose_report(
    result,
    scenario.layers,
    scenario.source_rate_per_second,
    beam_area_cm2,
  )
}

///|
/// Returns the layer with the largest dose rate.
pub fn maximum_layer_dose(report : DoseReport) -> LayerDose? {
  if report.layers.length() == 0 {
    return None
  }
  let mut best = report.layers[0]
  let mut i = 1
  while i < report.layers.length() {
    if report.layers[i].dose_rate_gy_per_hour > best.dose_rate_gy_per_hour {
      best = report.layers[i]
    }
    i = i + 1
  }
  Some(best)
}

///|
/// Returns a dose profile ordered by layer index.
pub fn dose_layer_profile(report : DoseReport) -> Array[(Double, Double)] {
  let result = []
  let mut depth = 0.0
  let mut i = 0
  while i < report.layers.length() {
    let layer = report.layers[i]
    result.push((depth, layer.dose_rate_gy_per_hour))
    depth = depth + layer.mass_grams
    i = i + 1
  }
  result
}

///|
/// Computes a mass-normalized dose ranking for layers.
pub fn mass_normalized_dose(report : DoseReport) -> Array[(String, Double)] {
  report.layers.map(layer => {
    (
      layer.material_name,
      safe_ratio(layer.dose_rate_gy_per_hour, layer.mass_grams),
    )
  })
}

///|
/// Computes a total dose after an occupancy adjustment.
pub fn occupancy_scaled_dose(
  report : DoseReport,
  occupancy : Double,
  duration_seconds : Double,
) -> Double {
  report.total_dose_gy_per_hour *
  clamp_probability(occupancy) *
  duration_seconds.max(0.0) /
  3600.0
}

///|
/// Computes a dose budget margin against a protection limit.
pub fn dose_budget_margin(
  report : DoseReport,
  protection_limit_gy : Double,
  duration_seconds : Double,
) -> Double {
  protection_limit_gy.max(0.0) -
  report.total_dose_gy_per_hour * duration_seconds.max(0.0) / 3600.0
}

///|
/// Builds a quality gate from a dose budget.
pub fn dose_budget_gate(
  report : DoseReport,
  protection_limit_gy : Double,
  duration_seconds : Double,
) -> QualityGate {
  let margin = dose_budget_margin(report, protection_limit_gy, duration_seconds)
  make_quality_gate(
    "dose-budget",
    margin >= 0.0,
    if margin >= 0.0 {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "margin_gy=" + margin.to_string(),
  )
}

///|
/// Computes a thermal report from deposition and material mass.
pub fn thermal_report_from_dose(
  report : DoseReport,
  thermal_resistance_k_per_w : Double,
) -> TimeDoseSeries {
  let points = []
  let mut i = 0
  while i < report.layers.length() {
    let layer = report.layers[i]
    let heat = absorbed_power_watts(
      layer.deposited_energy_mev_per_history,
      report.source_rate_per_second,
    )
    points.push({
      time_seconds: i.to_double(),
      value: steady_state_temperature_rise(heat, thermal_resistance_k_per_w),
      uncertainty: 0.0,
    })
    i = i + 1
  }
  make_time_dose_series(points)
}

///|
/// Returns the maximum thermal rise across a layer report.
pub fn maximum_thermal_rise(series : TimeDoseSeries) -> Double {
  series.peak
}

///|
/// Computes a quality report for dose and thermal limits.
pub fn dose_thermal_quality(
  report : DoseReport,
  protection_limit_gy : Double,
  duration_seconds : Double,
  thermal_limit_watts : Double,
  thermal_resistance_k_per_w : Double,
) -> QualityReport {
  let thermal = thermal_report_from_dose(report, thermal_resistance_k_per_w)
  let heat = thermal.peak / thermal_resistance_k_per_w.max(1.0e-12)
  let gates = [
    dose_budget_gate(report, protection_limit_gy, duration_seconds),
    make_quality_gate(
      "thermal-budget",
      heat <= thermal_limit_watts,
      if heat <= thermal_limit_watts {
        AuditSeverity::Info
      } else {
        AuditSeverity::Error
      },
      "heat_watts=" + heat.to_string(),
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
/// Produces a stable engineering report summary.
pub fn engineering_report_summary(report : DoseReport) -> String {
  let maximum = match maximum_layer_dose(report) {
    Some(layer) =>
      layer.material_name + ":" + layer.dose_rate_gy_per_hour.to_string()
    None => "none"
  }
  "layers=" +
  report.layers.length().to_string() +
  ",total_dose_gy_per_hour=" +
  report.total_dose_gy_per_hour.to_string() +
  ",maximum_layer=" +
  maximum
}
