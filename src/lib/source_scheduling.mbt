// Source composition, pulse scheduling, and emitted-photon accounting.

///|
/// Combines two decay schemes on a common normalized intensity scale.
pub fn combine_decay_schemes(
  first : DecayScheme,
  second : DecayScheme,
  first_fraction : Double,
) -> DecayScheme {
  let fraction = clamp_probability(first_fraction)
  let lines = []
  let mut i = 0
  while i < first.lines.length() {
    let line = first.lines[i]
    lines.push({ ..line, intensity: line.intensity * fraction })
    i = i + 1
  }
  i = 0
  while i < second.lines.length() {
    let line = second.lines[i]
    lines.push({ ..line, intensity: line.intensity * (1.0 - fraction) })
    i = i + 1
  }
  {
    nuclide: first.nuclide + "+" + second.nuclide,
    half_life_seconds: first.half_life_seconds.min(second.half_life_seconds),
    lines,
    branching_factor: fraction * first.branching_factor +
    (1.0 - fraction) * second.branching_factor,
  }
}

///|
/// Merges nearby photon lines and returns them in increasing energy order.
pub fn merge_source_lines(
  lines : Array[DecayLine],
  energy_tolerance_mev : Double,
) -> Array[DecayLine] {
  let remaining = lines.copy()
  let result = []
  while remaining.length() > 0 {
    let first = remaining[0]
    let _ = remaining.remove(0)
    let mut intensity = first.intensity
    let mut weighted_energy = first.energy_mev * first.intensity
    let matches = []
    let mut i = 0
    while i < remaining.length() {
      if (remaining[i].energy_mev - first.energy_mev).abs() <=
        energy_tolerance_mev.abs() {
        matches.push(i)
        intensity = intensity + remaining[i].intensity
        weighted_energy = weighted_energy +
          remaining[i].energy_mev * remaining[i].intensity
      }
      i = i + 1
    }
    let mut j = matches.length()
    while j > 0 {
      j = j - 1
      let _ = remaining.remove(matches[j])
    }
    let energy = if intensity <= 0.0 {
      first.energy_mev
    } else {
      weighted_energy / intensity
    }
    result.push({
      energy_mev: energy,
      intensity,
      label: first.label + "-merged",
    })
  }
  result
}

///|
/// Scales a decay scheme to an absolute activity.
pub fn scale_decay_scheme(
  scheme : DecayScheme,
  activity_bq : Double,
) -> Array[DecayLine] {
  let activity = activity_bq.max(0.0)
  scheme.lines.map(line => {
    ..line,
    intensity: line.intensity * activity * scheme.branching_factor,
  })
}

///|
/// Returns a pulse at a regularly spaced schedule index.
pub fn scheduled_pulse(
  start_seconds : Double,
  interval_seconds : Double,
  index : Int,
  duration_seconds : Double,
  activity_bq : Double,
  seed : Int64,
) -> SourcePulse {
  {
    start_seconds: start_seconds +
    interval_seconds.max(0.0) * index.max(0).to_double(),
    duration_seconds: duration_seconds.max(0.0),
    activity_bq: activity_bq.max(0.0),
    seed: derive_partition_seed(seed, index.max(0)),
  }
}

///|
/// Creates a regular train of source pulses.
pub fn regular_pulse_train(
  start_seconds : Double,
  interval_seconds : Double,
  duration_seconds : Double,
  activity_bq : Double,
  count : Int,
  seed : Int64,
) -> Array[SourcePulse] {
  let result = []
  let mut i = 0
  while i < count.max(0) {
    result.push(
      scheduled_pulse(
        start_seconds, interval_seconds, i, duration_seconds, activity_bq, seed,
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Returns the active pulse at a time coordinate.
pub fn active_pulse(
  pulses : Array[SourcePulse],
  time_seconds : Double,
) -> SourcePulse? {
  let mut i = 0
  while i < pulses.length() {
    let pulse = pulses[i]
    if time_seconds >= pulse.start_seconds &&
      time_seconds <= pulse.start_seconds + pulse.duration_seconds {
      return Some(pulse)
    }
    i = i + 1
  }
  None
}

///|
/// Integrates source activity over a pulse train.
pub fn pulse_train_activity_integral(pulses : Array[SourcePulse]) -> Double {
  pulses.fold(init=0.0, (total, pulse) => {
    total + pulse.activity_bq * pulse.duration_seconds.max(0.0)
  })
}

///|
/// Returns a time series of pulse activity on a regular grid.
pub fn pulse_train_series(
  pulses : Array[SourcePulse],
  window : TimeWindow,
  samples : Int,
) -> TimeDoseSeries {
  let times = uniform_grid(window.start_seconds, window.end_seconds, samples)
  let points = []
  let mut i = 0
  while i < times.length() {
    let value = match active_pulse(pulses, times[i]) {
      Some(pulse) => pulse.activity_bq
      None => 0.0
    }
    points.push({ time_seconds: times[i], value, uncertainty: 0.0 })
    i = i + 1
  }
  make_time_dose_series(points)
}

///|
/// Samples a decay scheme on a time grid at a fixed initial activity.
pub fn decay_scheme_series(
  scheme : DecayScheme,
  initial_activity_bq : Double,
  window : TimeWindow,
  samples : Int,
) -> Array[ActivitySample] {
  let times = uniform_grid(window.start_seconds, window.end_seconds, samples)
  let result = []
  let mut i = 0
  while i < times.length() {
    let activity = activity_at(
      initial_activity_bq,
      scheme.half_life_seconds,
      times[i],
    )
    result.push({
      time_seconds: times[i],
      activity_bq: activity,
      emitted_rate: emitted_photon_rate(activity, scheme),
    })
    i = i + 1
  }
  result
}

///|
/// Returns the emitted rate for a mixed source scheme.
pub fn mixed_emitted_rate(scheme : DecayScheme, activity_bq : Double) -> Double {
  emitted_photon_rate(activity_bq, scheme)
}

///|
/// Returns the average emitted photon energy of a mixed line set.
pub fn mixed_mean_energy(lines : Array[DecayLine]) -> Double {
  let mut weight = 0.0
  let mut energy = 0.0
  let mut i = 0
  while i < lines.length() {
    weight = weight + lines[i].intensity.max(0.0)
    energy = energy + lines[i].energy_mev * lines[i].intensity.max(0.0)
    i = i + 1
  }
  safe_ratio(energy, weight)
}

///|
/// Applies a threshold to a mixed line set and renormalizes intensity.
pub fn threshold_source_lines(
  lines : Array[DecayLine],
  minimum_energy_mev : Double,
) -> Array[DecayLine] {
  let selected = lines.filter(line => line.energy_mev >= minimum_energy_mev)
  let total = selected.fold(init=0.0, (sum, line) => {
    sum + line.intensity.max(0.0)
  })
  if total <= 0.0 {
    selected
  } else {
    selected.map(line => { ..line, intensity: line.intensity / total })
  }
}

///|
/// Computes integrated energy emitted over a time window.
pub fn integrated_source_energy(
  scheme : DecayScheme,
  activity_bq : Double,
  window : TimeWindow,
) -> Double {
  integrated_emitted_energy(activity_bq, scheme, window)
}

///|
/// Produces a compact source schedule summary.
pub fn source_schedule_summary(
  pulses : Array[SourcePulse],
  scheme : DecayScheme,
) -> String {
  "pulses=" +
  pulses.length().to_string() +
  ",activity_integral=" +
  pulse_train_activity_integral(pulses).to_string() +
  ",nuclide=" +
  scheme.nuclide +
  ",mean_energy=" +
  decay_scheme_mean_energy(scheme).to_string()
}
