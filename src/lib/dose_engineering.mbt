// Radiation-protection, dose accumulation, and exposure planning utilities.

///|
/// Converts an energy fluence in MeV/cm2 into absorbed dose for a material.
pub fn energy_fluence_to_dose(
  energy_fluence_mev_per_cm2 : Double,
  material : Material,
  energy_mev : Double,
) -> Double {
  if energy_fluence_mev_per_cm2 <= 0.0 || energy_mev <= 0.0 {
    0.0
  } else {
    kerma_from_energy_fluence(
      energy_fluence_mev_per_cm2,
      approximate_mass_energy_absorption(material, energy_mev),
    )
  }
}

///|
/// Converts a fluence rate into a dose rate in Gy/hour.
pub fn fluence_rate_to_dose_rate(
  fluence_rate_per_cm2_per_second : Double,
  material : Material,
  energy_mev : Double,
) -> Double {
  energy_fluence_to_dose(fluence_rate_per_cm2_per_second, material, energy_mev) *
  3600.0
}

///|
/// Applies a radiation weighting factor to obtain an equivalent dose.
pub fn equivalent_dose(
  dose_gy : Double,
  radiation_weighting_factor : Double,
) -> Double {
  dose_gy.max(0.0) * radiation_weighting_factor.max(0.0)
}

///|
/// Applies a tissue weighting factor to obtain an effective dose contribution.
pub fn effective_dose(
  equivalent_dose_sv : Double,
  tissue_weighting_factor : Double,
) -> Double {
  equivalent_dose_sv.max(0.0) * tissue_weighting_factor.max(0.0)
}

///|
/// Converts deposited energy per history to absorbed power.
pub fn absorbed_power_watts(
  deposited_mev_per_history : Double,
  histories_per_second : Double,
) -> Double {
  deposited_mev_per_history.max(0.0) *
  histories_per_second.max(0.0) *
  mev_to_joule
}

///|
/// Converts deposited energy and source rate into a heat load per mass.
pub fn heat_load_gy_per_second(
  deposited_mev_per_history : Double,
  source_rate_per_second : Double,
  mass_grams : Double,
) -> Double {
  if mass_grams <= 0.0 {
    0.0
  } else {
    absorbed_power_watts(deposited_mev_per_history, source_rate_per_second) /
    (mass_grams * 0.001)
  }
}

///|
/// Creates a dose scenario with normalized occupancy and duration.
pub fn DoseScenario::new(
  name : String,
  source : SourceConfig,
  layers : Array[ShieldingLayer],
  distance_cm : Double,
  occupancy : Double,
  duration_seconds : Double,
  source_rate_per_second : Double,
) -> DoseScenario {
  {
    name,
    source,
    layers,
    distance_cm: distance_cm.max(0.0),
    occupancy: clamp_probability(occupancy),
    duration_seconds: duration_seconds.max(0.0),
    source_rate_per_second: source_rate_per_second.max(0.0),
  }
}

///|
/// Returns the source's mean energy in a scenario.
pub fn DoseScenario::mean_energy(self : DoseScenario) -> Double {
  self.source.spectrum.mean_energy()
}

///|
/// Returns the analytical transmission of a scenario.
pub fn DoseScenario::transmission(self : DoseScenario) -> Double {
  energy_weighted_transmission(self.source.spectrum, self.layers)
}

///|
/// Returns a distance-scaled source fluence rate before shielding.
pub fn DoseScenario::unshielded_fluence_rate(self : DoseScenario) -> Double {
  inverse_square_rate(
    self.source_rate_per_second,
    1.0,
    self.distance_cm.max(1.0e-12),
  )
}

///|
/// Returns a distance- and shielding-scaled fluence rate.
pub fn DoseScenario::shielded_fluence_rate(self : DoseScenario) -> Double {
  self.unshielded_fluence_rate() * self.transmission()
}

///|
/// Estimates unshielded and shielded dose for a scenario.
pub fn evaluate_exposure(
  scenario : DoseScenario,
  material : Material,
  radiation_weighting_factor : Double,
  tissue_weighting_factor : Double,
) -> ExposureReport {
  let energy = scenario.mean_energy()
  let unshielded_rate = fluence_rate_to_dose_rate(
    scenario.unshielded_fluence_rate(),
    material,
    energy,
  )
  let shielded_rate = fluence_rate_to_dose_rate(
    scenario.shielded_fluence_rate(),
    material,
    energy,
  )
  let unshielded = unshielded_rate *
    scenario.duration_seconds *
    scenario.occupancy /
    3600.0
  let shielded = shielded_rate *
    scenario.duration_seconds *
    scenario.occupancy /
    3600.0
  let equivalent = equivalent_dose(shielded, radiation_weighting_factor)
  let effective = effective_dose(equivalent, tissue_weighting_factor)
  let limit = {
    name: "annual reference",
    annual_limit_gy: 0.02,
    warning_fraction: 0.8,
  }
  {
    scenario_name: scenario.name,
    unshielded_dose_gy: unshielded,
    shielded_dose_gy: effective,
    reduction_fraction: if unshielded <= 0.0 {
      0.0
    } else {
      1.0 - effective / unshielded
    },
    annualized_dose_gy: effective,
    limit,
    within_limit: effective <= limit.annual_limit_gy,
  }
}

///|
/// Creates a protection limit with safe non-negative values.
pub fn ProtectionLimit::new(
  name : String,
  annual_limit_gy : Double,
  warning_fraction : Double,
) -> ProtectionLimit {
  {
    name,
    annual_limit_gy: annual_limit_gy.max(0.0),
    warning_fraction: clamp_probability(warning_fraction),
  }
}

///|
/// Re-evaluates an exposure report against an explicit protection limit.
pub fn apply_protection_limit(
  report : ExposureReport,
  limit : ProtectionLimit,
) -> ExposureReport {
  {
    ..report,
    limit,
    within_limit: report.annualized_dose_gy <= limit.annual_limit_gy,
  }
}

///|
/// Computes annual dose from a daily dose and operating days.
pub fn annualize_daily_dose(
  daily_dose_gy : Double,
  operating_days : Int,
) -> Double {
  let days = if operating_days < 0 { 0 } else { operating_days }
  daily_dose_gy.max(0.0) * days.to_double()
}

///|
/// Computes an occupancy-weighted annual dose.
pub fn annualize_occupancy_dose(
  dose_rate_gy_per_hour : Double,
  hours_per_day : Double,
  days_per_year : Int,
  occupancy : Double,
) -> Double {
  dose_rate_gy_per_hour.max(0.0) *
  hours_per_day.max(0.0) *
  days_per_year.max(0).to_double() *
  clamp_probability(occupancy)
}

///|
/// Computes the required shielding transmission for a dose limit.
pub fn transmission_for_dose_limit(
  unshielded_dose_gy : Double,
  annual_limit_gy : Double,
) -> Double {
  if unshielded_dose_gy <= 0.0 {
    1.0
  } else {
    clamp_probability(annual_limit_gy / unshielded_dose_gy)
  }
}

///|
/// Computes the thickness required to meet a dose limit at one energy.
pub fn thickness_for_dose_limit(
  material : Material,
  energy_mev : Double,
  unshielded_dose_gy : Double,
  annual_limit_gy : Double,
) -> Double {
  required_material_thickness(
    material,
    energy_mev,
    transmission_for_dose_limit(unshielded_dose_gy, annual_limit_gy),
  )
}

///|
/// Returns the linear dose interpolation of a time series.
pub fn TimeDoseSeries::value_at(
  self : TimeDoseSeries,
  time_seconds : Double,
) -> Double {
  if self.points.length() == 0 {
    return 0.0
  }
  if time_seconds <= self.points[0].time_seconds {
    return self.points[0].value
  }
  let last = self.points.length() - 1
  if time_seconds >= self.points[last].time_seconds {
    return self.points[last].value
  }
  let mut i = 1
  while i < self.points.length() {
    if time_seconds <= self.points[i].time_seconds {
      return linear_interpolate(
        self.points[i - 1].time_seconds,
        self.points[i - 1].value,
        self.points[i].time_seconds,
        self.points[i].value,
        time_seconds,
      )
    }
    i = i + 1
  }
  self.points[last].value
}

///|
/// Builds a time-dose series from sampled points.
pub fn make_time_dose_series(points : Array[TimeDosePoint]) -> TimeDoseSeries {
  let samples = []
  let mut i = 0
  while i < points.length() {
    samples.push((points[i].time_seconds, points[i].value))
    i = i + 1
  }
  let integral = integrate_trapezoid(samples)
  let mut peak = 0.0
  let mut peak_time = 0.0
  i = 0
  while i < points.length() {
    if points[i].value > peak {
      peak = points[i].value
      peak_time = points[i].time_seconds
    }
    i = i + 1
  }
  { points, integral, peak, peak_time_seconds: peak_time }
}

///|
/// Samples a constant dose rate through a time window.
pub fn constant_dose_series(
  rate_gy_per_hour : Double,
  window : TimeWindow,
  samples : Int,
) -> TimeDoseSeries {
  let times = uniform_grid(window.start_seconds, window.end_seconds, samples)
  let points = []
  let mut i = 0
  while i < times.length() {
    points.push({
      time_seconds: times[i],
      value: rate_gy_per_hour.max(0.0),
      uncertainty: 0.0,
    })
    i = i + 1
  }
  make_time_dose_series(points)
}

///|
/// Produces a decay-weighted dose-rate time series.
pub fn decay_dose_series(
  initial_rate_gy_per_hour : Double,
  half_life_seconds : Double,
  window : TimeWindow,
  samples : Int,
) -> TimeDoseSeries {
  let times = uniform_grid(window.start_seconds, window.end_seconds, samples)
  let points = []
  let mut i = 0
  while i < times.length() {
    let value = initial_rate_gy_per_hour.max(0.0) *
      decay_survival_fraction(half_life_seconds, times[i])
    points.push({ time_seconds: times[i], value, uncertainty: 0.0 })
    i = i + 1
  }
  make_time_dose_series(points)
}

///|
/// Converts a transport result into a layer dose report and scales it by time.
pub fn scale_dose_report_in_time(
  report : DoseReport,
  duration_seconds : Double,
) -> DoseReport {
  let scale = duration_seconds.max(0.0) / 3600.0
  let layers = []
  let mut i = 0
  while i < report.layers.length() {
    let layer = report.layers[i]
    layers.push({
      ..layer,
      dose_rate_gy_per_hour: layer.dose_rate_gy_per_hour,
      dose_gy_per_history: layer.dose_gy_per_history * scale,
    })
    i = i + 1
  }
  {
    ..report,
    layers,
    total_dose_gy_per_hour: report.total_dose_gy_per_hour * scale,
  }
}

///|
/// Returns the dose reduction ratio between two reports.
pub fn dose_reduction_ratio(
  unshielded : DoseReport,
  shielded : DoseReport,
) -> Double {
  if unshielded.total_dose_gy_per_hour <= 0.0 {
    0.0
  } else {
    clamp_probability(
      1.0 - shielded.total_dose_gy_per_hour / unshielded.total_dose_gy_per_hour,
    )
  }
}

///|
/// Returns a source rate that would produce a target dose rate.
pub fn source_rate_for_target_dose(
  target_dose_rate_gy_per_hour : Double,
  dose_rate_per_source_history : Double,
) -> Double {
  safe_ratio(
    target_dose_rate_gy_per_hour.max(0.0),
    dose_rate_per_source_history.max(0.0),
  )
}

///|
/// Computes a layer heat load from a dose report.
pub fn heat_load_from_dose_report(
  report : DoseReport,
  layer_index : Int,
  mass_grams : Double,
) -> Double {
  match report.layers.get(layer_index) {
    Some(layer) =>
      layer.dose_rate_gy_per_hour * mass_grams.max(0.0) * 0.001 / 3600.0
    None => 0.0
  }
}

///|
/// Returns a compact exposure summary.
pub fn exposure_summary(report : ExposureReport) -> String {
  report.scenario_name +
  ",unshielded_gy=" +
  report.unshielded_dose_gy.to_string() +
  ",shielded_gy=" +
  report.shielded_dose_gy.to_string() +
  ",within_limit=" +
  report.within_limit.to_string()
}
