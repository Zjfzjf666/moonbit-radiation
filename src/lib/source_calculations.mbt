// Spectrum-level source and shielding calculations for application code.

///|
/// Returns the sum of line probabilities without changing the spectrum.
pub fn spectrum_probability_sum(spectrum : EnergySpectrum) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < spectrum.lines.length() {
    total = total + spectrum.lines[i].probability
    i = i + 1
  }
  total
}

///|
/// Returns the energy fluence carried by a spectrum at a given fluence.
pub fn spectrum_energy_fluence(
  spectrum : EnergySpectrum,
  fluence_per_cm2 : Double,
) -> Double {
  if fluence_per_cm2 <= 0.0 {
    return 0.0
  }
  let mut mean_energy = 0.0
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    mean_energy = mean_energy + line.energy * line.probability
    i = i + 1
  }
  mean_energy * fluence_per_cm2
}

///|
/// Returns the total fluence required to deliver an energy fluence.
pub fn fluence_from_energy_fluence(
  spectrum : EnergySpectrum,
  energy_fluence_mev_per_cm2 : Double,
) -> Double {
  let mean_energy = spectrum.mean_energy()
  if mean_energy <= 0.0 || energy_fluence_mev_per_cm2 <= 0.0 {
    0.0
  } else {
    energy_fluence_mev_per_cm2 / mean_energy
  }
}

///|
/// Computes the energy-weighted transmission through a slab stack.
pub fn energy_weighted_transmission(
  spectrum : EnergySpectrum,
  layers : Array[ShieldingLayer],
) -> Double {
  let normalized = spectrum.normalize()
  let stack = LayerStack::from_layers(layers)
  let mut result = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    let line = normalized.lines[i]
    result = result +
      line.energy * line.probability * stack.analytic_transmission(line.energy)
    i = i + 1
  }
  let mean_energy = normalized.mean_energy()
  if mean_energy <= 0.0 {
    0.0
  } else {
    result / mean_energy
  }
}

///|
/// Computes the mean energy of photons that survive a narrow-beam stack.
pub fn transmitted_mean_energy(
  spectrum : EnergySpectrum,
  layers : Array[ShieldingLayer],
) -> Double {
  let normalized = spectrum.normalize()
  let stack = LayerStack::from_layers(layers)
  let mut weighted_energy = 0.0
  let mut weighted_probability = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    let line = normalized.lines[i]
    let weight = line.probability * stack.analytic_transmission(line.energy)
    weighted_energy = weighted_energy + line.energy * weight
    weighted_probability = weighted_probability + weight
    i = i + 1
  }
  safe_ratio(weighted_energy, weighted_probability)
}

///|
/// Computes the variance of the transmitted photon energy.
pub fn transmitted_energy_variance(
  spectrum : EnergySpectrum,
  layers : Array[ShieldingLayer],
) -> Double {
  let normalized = spectrum.normalize()
  let stack = LayerStack::from_layers(layers)
  let mut first = 0.0
  let mut second = 0.0
  let mut weight = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    let line = normalized.lines[i]
    let contribution = line.probability *
      stack.analytic_transmission(line.energy)
    first = first + line.energy * contribution
    second = second + line.energy * line.energy * contribution
    weight = weight + contribution
    i = i + 1
  }
  if weight <= 0.0 {
    0.0
  } else {
    let mean = first / weight
    let variance = second / weight - mean * mean
    if variance < 0.0 {
      0.0
    } else {
      variance
    }
  }
}

///|
/// Applies several filtering layers and renormalizes the resulting spectrum.
pub fn filter_stack_spectrum(
  spectrum : EnergySpectrum,
  layers : Array[ShieldingLayer],
) -> EnergySpectrum {
  let stack = LayerStack::from_layers(layers)
  let lines = []
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    let transmission = stack.analytic_transmission(line.energy)
    lines.push(EnergyLine::new(line.energy, line.probability * transmission))
    i = i + 1
  }
  EnergySpectrum::from_lines(lines)
}

///|
/// Returns the fraction of normalized probability above an energy threshold.
pub fn spectrum_probability_above(
  spectrum : EnergySpectrum,
  threshold : Double,
) -> Double {
  let normalized = spectrum.normalize()
  let mut probability = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    if normalized.lines[i].energy >= threshold {
      probability = probability + normalized.lines[i].probability
    }
    i = i + 1
  }
  probability
}

///|
/// Returns the probability-weighted energy contribution above a threshold.
pub fn spectrum_energy_above(
  spectrum : EnergySpectrum,
  threshold : Double,
) -> Double {
  let normalized = spectrum.normalize()
  let mut energy = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    let line = normalized.lines[i]
    if line.energy >= threshold {
      energy = energy + line.energy * line.probability
    }
    i = i + 1
  }
  energy
}

///|
/// Returns a spectrum with all lines below the cutoff removed.
pub fn trim_spectrum_below(
  spectrum : EnergySpectrum,
  minimum_energy : Double,
) -> EnergySpectrum {
  let lines = []
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    if line.energy >= minimum_energy && line.probability > 0.0 {
      lines.push(line)
    }
    i = i + 1
  }
  EnergySpectrum::from_lines(lines)
}

///|
/// Converts activity in Bq and elapsed time into emitted photon histories.
pub fn emitted_histories(
  activity_bq : Double,
  elapsed_seconds : Double,
  photons_per_decay : Double,
) -> Double {
  if activity_bq <= 0.0 || elapsed_seconds <= 0.0 || photons_per_decay <= 0.0 {
    0.0
  } else {
    activity_bq * elapsed_seconds * photons_per_decay
  }
}

///|
/// Applies inverse-square scaling to a source rate between two distances.
pub fn inverse_square_rate(
  source_rate : Double,
  reference_distance_cm : Double,
  distance_cm : Double,
) -> Double {
  if source_rate <= 0.0 || reference_distance_cm <= 0.0 || distance_cm <= 0.0 {
    0.0
  } else {
    source_rate *
    (reference_distance_cm / distance_cm) *
    (reference_distance_cm / distance_cm)
  }
}

///|
/// Applies analytical shielding to an unshielded source rate.
pub fn shielded_source_rate(
  source_rate : Double,
  distance_cm : Double,
  layers : Array[ShieldingLayer],
  energy : Double,
) -> Double {
  if source_rate <= 0.0 || distance_cm <= 0.0 {
    0.0
  } else {
    inverse_square_rate(source_rate, 1.0, distance_cm) *
    LayerStack::from_layers(layers).analytic_buildup_transmission(energy)
  }
}

///|
/// Estimates a spectrum dose coefficient from mass-energy absorption.
pub fn spectrum_dose_coefficient(
  spectrum : EnergySpectrum,
  material : Material,
) -> Double {
  let normalized = spectrum.normalize()
  let mut coefficient = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    let line = normalized.lines[i]
    coefficient = coefficient +
      line.probability * photon_dose_coefficient(material, line.energy)
    i = i + 1
  }
  coefficient
}

///|
/// Returns the first line at or above a requested energy.
pub fn first_line_at_or_above(
  spectrum : EnergySpectrum,
  energy : Double,
) -> EnergyLine? {
  let mut i = 0
  while i < spectrum.lines.length() {
    if spectrum.lines[i].energy >= energy {
      return Some(spectrum.lines[i])
    }
    i = i + 1
  }
  None
}

///|
/// Returns a compact weighted summary useful for log records.
pub fn spectrum_calculation_summary(spectrum : EnergySpectrum) -> String {
  "lines=" +
  spectrum.length().to_string() +
  ",probability=" +
  spectrum_probability_sum(spectrum).to_string() +
  ",mean_energy_mev=" +
  spectrum.mean_energy().to_string() +
  ",min_energy_mev=" +
  spectrum.minimum_energy().to_string() +
  ",max_energy_mev=" +
  spectrum.maximum_energy().to_string()
}
