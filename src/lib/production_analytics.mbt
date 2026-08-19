// Cross-module analytics used by notebooks and acceptance reports.

///|
/// Computes a source-weighted, shielded energy fluence from line data.
pub fn shielded_source_energy(
  lines : Array[DecayLine],
  layers : Array[ShieldingLayer],
  source_rate_per_second : Double,
) -> Double {
  let stack = LayerStack::from_layers(layers)
  let mut total = 0.0
  let mut i = 0
  while i < lines.length() {
    let line = lines[i]
    total = total +
      line.energy_mev *
      line.intensity.max(0.0) *
      stack.analytic_transmission(line.energy_mev)
    i = i + 1
  }
  total * source_rate_per_second.max(0.0)
}

///|
/// Computes a source-weighted absorbed energy across an assembly.
pub fn absorbed_source_energy(
  lines : Array[DecayLine],
  layers : Array[ShieldingLayer],
  source_rate_per_second : Double,
) -> Double {
  let emitted = lines.fold(init=0.0, (total, line) => {
    total + line.energy_mev * line.intensity.max(0.0)
  })
  (
    emitted -
    shielded_source_energy(lines, layers, source_rate_per_second) /
    source_rate_per_second.max(1.0e-30)
  ) *
  source_rate_per_second.max(0.0)
}

///|
/// Computes an energy-dependent exposure curve for a source line set.
pub fn source_exposure_curve(
  lines : Array[DecayLine],
  layers : Array[ShieldingLayer],
) -> Array[RegressionPoint] {
  let stack = LayerStack::from_layers(layers)
  lines.map(line => {
    calibration_point(
      line.energy_mev,
      stack.analytic_transmission(line.energy_mev),
      line.intensity,
      line.label,
    )
  })
}

///|
/// Returns the line that contributes the largest shielded energy.
pub fn dominant_shielded_line(
  lines : Array[DecayLine],
  layers : Array[ShieldingLayer],
) -> DecayLine? {
  if lines.length() == 0 {
    return None
  }
  let stack = LayerStack::from_layers(layers)
  let mut best = lines[0]
  let mut value = best.energy_mev *
    best.intensity *
    stack.analytic_transmission(best.energy_mev)
  let mut i = 1
  while i < lines.length() {
    let candidate = lines[i]
    let score = candidate.energy_mev *
      candidate.intensity *
      stack.analytic_transmission(candidate.energy_mev)
    if score > value {
      value = score
      best = candidate
    }
    i = i + 1
  }
  Some(best)
}

///|
/// Computes a detector count budget from a source line set.
pub fn detector_count_budget(
  lines : Array[DecayLine],
  detector : DetectorModel,
  material : Material,
  distance_cm : Double,
  duration_seconds : Double,
  activity_bq : Double,
) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < lines.length() {
    let response = detector_response(
      detector,
      material,
      lines[i].energy_mev,
      distance_cm,
    )
    total = total +
      lines[i].intensity.max(0.0) * response.full_energy_efficiency
    i = i + 1
  }
  total * activity_bq.max(0.0) * duration_seconds.max(0.0)
}

///|
/// Computes a detector spectrum from a source line set and an acquisition time.
pub fn line_spectrum_acquisition(
  lines : Array[DecayLine],
  detector : DetectorModel,
  material : Material,
  distance_cm : Double,
  duration_seconds : Double,
  activity_bq : Double,
  minimum_mev : Double,
  maximum_mev : Double,
  bins : Int,
) -> BinnedSpectrum {
  let spectrum = BinnedSpectrum::new(minimum_mev, maximum_mev, bins)
  let time = duration_seconds.max(0.0)
  let mut i = 0
  while i < lines.length() {
    let response = detector_response(
      detector,
      material,
      lines[i].energy_mev,
      distance_cm,
    )
    let counts = lines[i].intensity.max(0.0) *
      activity_bq.max(0.0) *
      time *
      response.full_energy_efficiency
    spectrum.add(lines[i].energy_mev, counts)
    i = i + 1
  }
  spectrum.live_time_seconds = time
  spectrum.real_time_seconds = time
  spectrum
}

///|
/// Computes count loss under a dead-time model.
pub fn dead_time_count_budget(
  incident_rate : Double,
  duration_seconds : Double,
  dead_time_seconds : Double,
  model : DeadTimeModel,
) -> Double {
  let observed_rate = match model {
    DeadTimeModel::NonParalyzable =>
      correct_nonparalyzable_rate(incident_rate, dead_time_seconds)
    DeadTimeModel::Paralyzable =>
      correct_paralyzable_rate(incident_rate, dead_time_seconds)
  }
  observed_rate * duration_seconds.max(0.0)
}

///|
/// Computes a full energy peak fraction in a window.
pub fn line_window_fraction(
  line : DecayLine,
  detector : DetectorModel,
  window : EnergyWindow,
) -> Double {
  gaussian_window_probability(
    line.energy_mev,
    detector_resolution_sigma(detector, line.energy_mev),
    window,
  )
}

///|
/// Computes a region-of-interest count budget.
pub fn line_roi_budget(
  lines : Array[DecayLine],
  detector : DetectorModel,
  window : EnergyWindow,
  duration_seconds : Double,
  activity_bq : Double,
) -> Double {
  lines.fold(init=0.0, (total, line) => {
    total +
    line.intensity.max(0.0) * line_window_fraction(line, detector, window)
  }) *
  duration_seconds.max(0.0) *
  activity_bq.max(0.0)
}

///|
/// Produces a cross-domain production summary.
pub fn production_analytics_summary(
  lines : Array[DecayLine],
  layers : Array[ShieldingLayer],
  activity_bq : Double,
) -> String {
  "lines=" +
  lines.length().to_string() +
  ",layers=" +
  layers.length().to_string() +
  ",emitted_rate=" +
  lines
  .fold(init=0.0, (total, line) => total + line.intensity.max(0.0))
  .to_string() +
  ",shielded_energy_rate=" +
  shielded_source_energy(lines, layers, activity_bq).to_string()
}
