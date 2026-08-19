// Decay schemes, time schedules, and source-rate utilities.

///|
/// Converts an energy value into MeV.
pub fn energy_to_mev(value : Double, unit : EnergyUnit) -> Double {
  match unit {
    EnergyUnit::ElectronVolt => value * 1.0e-6
    EnergyUnit::KiloElectronVolt => value * 1.0e-3
    EnergyUnit::MegaElectronVolt => value
    EnergyUnit::Joule => value / mev_to_joule
  }
}

///|
/// Converts an MeV energy into a requested unit.
pub fn energy_from_mev(value_mev : Double, unit : EnergyUnit) -> Double {
  match unit {
    EnergyUnit::ElectronVolt => value_mev * 1.0e6
    EnergyUnit::KiloElectronVolt => value_mev * 1.0e3
    EnergyUnit::MegaElectronVolt => value_mev
    EnergyUnit::Joule => value_mev * mev_to_joule
  }
}

///|
/// Converts a length value into centimetres.
pub fn length_to_cm(value : Double, unit : LengthUnit) -> Double {
  match unit {
    LengthUnit::Millimeter => value * 0.1
    LengthUnit::Centimeter => value
    LengthUnit::Meter => value * 100.0
  }
}

///|
/// Converts centimetres into a requested length unit.
pub fn length_from_cm(value_cm : Double, unit : LengthUnit) -> Double {
  match unit {
    LengthUnit::Millimeter => value_cm * 10.0
    LengthUnit::Centimeter => value_cm
    LengthUnit::Meter => value_cm * 0.01
  }
}

///|
/// Converts a time value into seconds.
pub fn time_to_seconds(value : Double, unit : TimeUnit) -> Double {
  match unit {
    TimeUnit::Second => value
    TimeUnit::Minute => value * 60.0
    TimeUnit::Hour => value * 3600.0
    TimeUnit::Day => value * 86400.0
  }
}

///|
/// Converts seconds into a requested time unit.
pub fn time_from_seconds(value_seconds : Double, unit : TimeUnit) -> Double {
  match unit {
    TimeUnit::Second => value_seconds
    TimeUnit::Minute => value_seconds / 60.0
    TimeUnit::Hour => value_seconds / 3600.0
    TimeUnit::Day => value_seconds / 86400.0
  }
}

///|
/// Creates a physical quantity with a stable textual unit.
pub fn quantity(value : Double, unit : String) -> PhysicalQuantity {
  { value, unit }
}

///|
/// Returns the decay constant for a positive half-life.
pub fn decay_constant(half_life_seconds : Double) -> Double {
  if half_life_seconds <= 0.0 {
    0.0
  } else {
    @math.ln(2.0) / half_life_seconds
  }
}

///|
/// Returns the surviving fraction after elapsed time.
pub fn decay_survival_fraction(
  half_life_seconds : Double,
  elapsed_seconds : Double,
) -> Double {
  if half_life_seconds <= 0.0 || elapsed_seconds <= 0.0 {
    if elapsed_seconds <= 0.0 {
      1.0
    } else {
      0.0
    }
  } else {
    @math.exp(-decay_constant(half_life_seconds) * elapsed_seconds)
  }
}

///|
/// Evaluates activity after elapsed time.
pub fn activity_at(
  activity_bq : Double,
  half_life_seconds : Double,
  elapsed_seconds : Double,
) -> Double {
  if activity_bq <= 0.0 {
    0.0
  } else {
    activity_bq * decay_survival_fraction(half_life_seconds, elapsed_seconds)
  }
}

///|
/// Integrates activity over a time interval.
pub fn integrated_activity(
  activity_bq : Double,
  half_life_seconds : Double,
  window : TimeWindow,
) -> Double {
  let start = window.start_seconds.max(0.0)
  let end = window.end_seconds.max(start)
  if activity_bq <= 0.0 || end <= start {
    0.0
  } else {
    let constant = decay_constant(half_life_seconds)
    if constant <= 0.0 {
      activity_bq * (end - start)
    } else {
      activity_bq /
      constant *
      (@math.exp(-constant * start) - @math.exp(-constant * end))
    }
  }
}

///|
/// Creates a time window after ordering and clamping its endpoints.
pub fn TimeWindow::new(
  start_seconds : Double,
  end_seconds : Double,
) -> TimeWindow {
  {
    start_seconds: start_seconds.min(end_seconds),
    end_seconds: start_seconds.max(end_seconds),
  }
}

///|
/// Returns the width of a time window.
pub fn TimeWindow::duration(self : TimeWindow) -> Double {
  (self.end_seconds - self.start_seconds).max(0.0)
}

///|
/// Returns whether a time lies inside a window.
pub fn TimeWindow::contains(self : TimeWindow, time_seconds : Double) -> Bool {
  time_seconds >= self.start_seconds && time_seconds <= self.end_seconds
}

///|
/// Returns the overlap of two windows, if non-empty.
pub fn intersect_time_windows(
  first : TimeWindow,
  second : TimeWindow,
) -> TimeWindow? {
  let start = first.start_seconds.max(second.start_seconds)
  let end = first.end_seconds.min(second.end_seconds)
  if end < start {
    None
  } else {
    Some({ start_seconds: start, end_seconds: end })
  }
}

///|
/// Splits a time window into equal-duration pieces.
pub fn split_time_window(
  window : TimeWindow,
  pieces : Int,
) -> Array[TimeWindow] {
  let count = if pieces <= 0 { 1 } else { pieces }
  let result = []
  let width = window.duration() / count.to_double()
  let mut i = 0
  while i < count {
    result.push({
      start_seconds: window.start_seconds + i.to_double() * width,
      end_seconds: window.start_seconds + (i + 1).to_double() * width,
    })
    i = i + 1
  }
  result
}

///|
/// Returns a canonical Co-60 decay scheme.
pub fn decay_scheme_cobalt_60() -> DecayScheme {
  {
    nuclide: "Co-60",
    half_life_seconds: 5.2714 * 365.25 * 86400.0,
    lines: [
      { energy_mev: 1.1732, intensity: 0.9985, label: "gamma-1" },
      { energy_mev: 1.3325, intensity: 0.9998, label: "gamma-2" },
    ],
    branching_factor: 1.0,
  }
}

///|
/// Returns a canonical Cs-137 decay scheme.
pub fn decay_scheme_cesium_137() -> DecayScheme {
  {
    nuclide: "Cs-137",
    half_life_seconds: 30.05 * 365.25 * 86400.0,
    lines: [{ energy_mev: 0.661657, intensity: 0.851, label: "gamma" }],
    branching_factor: 1.0,
  }
}

///|
/// Returns a simplified Am-241 decay scheme.
pub fn decay_scheme_americium_241() -> DecayScheme {
  {
    nuclide: "Am-241",
    half_life_seconds: 432.2 * 365.25 * 86400.0,
    lines: [{ energy_mev: 0.05954, intensity: 0.359, label: "gamma" }],
    branching_factor: 1.0,
  }
}

///|
/// Returns a representative Ir-192 line scheme for industrial radiography.
pub fn decay_scheme_iridium_192() -> DecayScheme {
  {
    nuclide: "Ir-192",
    half_life_seconds: 73.83 * 86400.0,
    lines: [
      { energy_mev: 0.3165, intensity: 0.829, label: "line-1" },
      { energy_mev: 0.4681, intensity: 0.478, label: "line-2" },
      { energy_mev: 0.6044, intensity: 0.083, label: "line-3" },
    ],
    branching_factor: 1.0,
  }
}

///|
/// Returns the total line intensity of a decay scheme.
pub fn decay_scheme_intensity(scheme : DecayScheme) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < scheme.lines.length() {
    total = total + scheme.lines[i].intensity.max(0.0)
    i = i + 1
  }
  total * scheme.branching_factor.max(0.0)
}

///|
/// Converts a decay scheme into a normalized photon spectrum.
pub fn decay_scheme_spectrum(scheme : DecayScheme) -> EnergySpectrum {
  let total = decay_scheme_intensity(scheme)
  let lines = []
  let mut i = 0
  while i < scheme.lines.length() {
    let line = scheme.lines[i]
    let probability = if total <= 0.0 {
      0.0
    } else {
      line.intensity.max(0.0) / total
    }
    lines.push(EnergyLine::new(line.energy_mev, probability))
    i = i + 1
  }
  EnergySpectrum::from_lines(lines)
}

///|
/// Returns the mean emitted energy per decay.
pub fn decay_scheme_mean_energy(scheme : DecayScheme) -> Double {
  let mut total_energy = 0.0
  let mut total_intensity = 0.0
  let mut i = 0
  while i < scheme.lines.length() {
    total_energy = total_energy +
      scheme.lines[i].energy_mev * scheme.lines[i].intensity.max(0.0)
    total_intensity = total_intensity + scheme.lines[i].intensity.max(0.0)
    i = i + 1
  }
  safe_ratio(total_energy, total_intensity)
}

///|
/// Samples an emitted line energy from a decay scheme.
pub fn sample_decay_energy(scheme : DecayScheme, prng : PRNG) -> Double {
  decay_scheme_spectrum(scheme).sample(prng)
}

///|
/// Returns the photon rate emitted by an active source.
pub fn emitted_photon_rate(
  activity_bq : Double,
  scheme : DecayScheme,
) -> Double {
  activity_bq.max(0.0) * decay_scheme_intensity(scheme)
}

///|
/// Produces regular activity samples over a time window.
pub fn activity_series(
  activity_bq : Double,
  half_life_seconds : Double,
  window : TimeWindow,
  samples : Int,
) -> Array[ActivitySample] {
  let times = uniform_grid(window.start_seconds, window.end_seconds, samples)
  let result = []
  let mut i = 0
  while i < times.length() {
    let activity = activity_at(activity_bq, half_life_seconds, times[i])
    result.push({
      time_seconds: times[i],
      activity_bq: activity,
      emitted_rate: activity,
    })
    i = i + 1
  }
  result
}

///|
/// Returns the source rate of a pulse at a time.
pub fn SourcePulse::rate_at(
  self : SourcePulse,
  time_seconds : Double,
) -> Double {
  if time_seconds < self.start_seconds ||
    time_seconds > self.start_seconds + self.duration_seconds {
    0.0
  } else {
    self.activity_bq.max(0.0)
  }
}

///|
/// Returns the number of histories emitted by a pulse.
pub fn SourcePulse::histories(self : SourcePulse) -> Double {
  self.activity_bq.max(0.0) * self.duration_seconds.max(0.0)
}

///|
/// Creates a uniform pulse train over a time window.
pub fn pulse_train(
  window : TimeWindow,
  pulse_duration : Double,
  gap : Double,
  activity_bq : Double,
  seed : Int64,
) -> Array[SourcePulse] {
  let result = []
  let width = pulse_duration.max(0.0)
  let stride = (width + gap.max(0.0)).max(1.0e-12)
  let mut start = window.start_seconds
  let mut index = 0
  while start < window.end_seconds - 1.0e-12 {
    let duration = width.min(window.end_seconds - start)
    if duration > 0.0 {
      result.push({
        start_seconds: start,
        duration_seconds: duration,
        activity_bq,
        seed: seed + index.to_int64(),
      })
    }
    start = start + stride
    index = index + 1
  }
  result
}

///|
/// Sums a pulse train over a time interval.
pub fn pulse_train_histories(
  pulses : Array[SourcePulse],
  window : TimeWindow,
) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < pulses.length() {
    let pulse_window = TimeWindow::new(
      pulses[i].start_seconds,
      pulses[i].start_seconds + pulses[i].duration_seconds,
    )
    match intersect_time_windows(pulse_window, window) {
      Some(overlap) =>
        total = total + pulses[i].activity_bq.max(0.0) * overlap.duration()
      None => ()
    }
    i = i + 1
  }
  total
}

///|
/// Combines two decay line arrays, retaining labels for reporting.
pub fn combine_decay_lines(
  first : Array[DecayLine],
  second : Array[DecayLine],
) -> Array[DecayLine] {
  let result = []
  let mut i = 0
  while i < first.length() {
    result.push(first[i])
    i = i + 1
  }
  i = 0
  while i < second.length() {
    result.push(second[i])
    i = i + 1
  }
  result
}

///|
/// Applies attenuation to every decay line and returns the surviving energy.
pub fn attenuated_decay_lines(
  scheme : DecayScheme,
  layers : Array[ShieldingLayer],
) -> Array[DecayLine] {
  let stack = LayerStack::from_layers(layers)
  let result = []
  let mut i = 0
  while i < scheme.lines.length() {
    let line = scheme.lines[i]
    let transmission = stack.analytic_transmission(line.energy_mev)
    result.push({
      energy_mev: line.energy_mev,
      intensity: line.intensity * transmission,
      label: line.label,
    })
    i = i + 1
  }
  result
}

///|
/// Returns a line spectrum with intensities below a threshold removed.
pub fn threshold_decay_lines(
  scheme : DecayScheme,
  minimum_energy : Double,
) -> DecayScheme {
  let lines = []
  let mut i = 0
  while i < scheme.lines.length() {
    if scheme.lines[i].energy_mev >= minimum_energy {
      lines.push(scheme.lines[i])
    }
    i = i + 1
  }
  { ..scheme, lines, }
}

///|
/// Returns the total energy emitted over a window.
pub fn integrated_emitted_energy(
  activity_bq : Double,
  scheme : DecayScheme,
  window : TimeWindow,
) -> Double {
  integrated_activity(activity_bq, scheme.half_life_seconds, window) *
  decay_scheme_mean_energy(scheme)
}

///|
/// Returns the fraction of a cone's solid angle accepted by its half-angle.
pub fn cone_solid_angle_fraction(half_angle_radians : Double) -> Double {
  let angle = clamp_double(half_angle_radians, 0.0, @math.PI)
  (1.0 - @math.cos(angle)) * 0.5
}

///|
/// Returns the geometric fraction subtended by a circular detector.
pub fn circular_detector_fraction(
  radius_cm : Double,
  distance_cm : Double,
) -> Double {
  if radius_cm <= 0.0 || distance_cm <= 0.0 {
    0.0
  } else {
    let angle = @math.atan(radius_cm / distance_cm)
    cone_solid_angle_fraction(angle)
  }
}

///|
/// Returns a deterministic source weight for a point-to-detector distance.
pub fn source_geometric_weight(
  source_rate : Double,
  detector_area_cm2 : Double,
  distance_cm : Double,
) -> Double {
  if source_rate <= 0.0 || detector_area_cm2 <= 0.0 || distance_cm <= 0.0 {
    0.0
  } else {
    source_rate *
    detector_area_cm2 /
    (4.0 * @math.PI * distance_cm * distance_cm)
  }
}

///|
/// Returns a compact source scheme summary for logs.
pub fn decay_scheme_summary(scheme : DecayScheme) -> String {
  scheme.nuclide +
  ",half_life_s=" +
  scheme.half_life_seconds.to_string() +
  ",lines=" +
  scheme.lines.length().to_string() +
  ",intensity=" +
  decay_scheme_intensity(scheme).to_string()
}
