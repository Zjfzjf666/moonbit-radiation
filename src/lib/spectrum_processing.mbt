// Spectrum construction, line bookkeeping, and response diagnostics.

///|
/// Converts decay lines into a normalized energy spectrum.
pub fn lines_to_spectrum(lines : Array[DecayLine]) -> EnergySpectrum {
  let energy_lines = lines.map(line => {
    energy: line.energy_mev,
    probability: line.intensity.max(0.0),
  })
  EnergySpectrum::from_lines(energy_lines).normalize()
}

///|
/// Converts an energy spectrum back to labeled source lines.
pub fn spectrum_to_lines(
  spectrum : EnergySpectrum,
  label : String,
) -> Array[DecayLine] {
  spectrum.lines.map(line => {
    energy_mev: line.energy,
    intensity: line.probability,
    label,
  })
}

///|
/// Applies a spectral energy threshold and renormalizes probabilities.
pub fn spectrum_threshold(
  spectrum : EnergySpectrum,
  minimum_energy_mev : Double,
) -> EnergySpectrum {
  let lines = spectrum.lines.filter(line => line.energy >= minimum_energy_mev)
  EnergySpectrum::from_lines(lines).normalize()
}

///|
/// Combines two spectra using an explicit mixture weight.
pub fn mix_spectra(
  first : EnergySpectrum,
  second : EnergySpectrum,
  first_fraction : Double,
) -> EnergySpectrum {
  let fraction = clamp_probability(first_fraction)
  let lines = []
  let normalized_first = first.normalize()
  let normalized_second = second.normalize()
  let mut i = 0
  while i < normalized_first.lines.length() {
    lines.push({
      energy: normalized_first.lines[i].energy,
      probability: normalized_first.lines[i].probability * fraction,
    })
    i = i + 1
  }
  i = 0
  while i < normalized_second.lines.length() {
    lines.push({
      energy: normalized_second.lines[i].energy,
      probability: normalized_second.lines[i].probability * (1.0 - fraction),
    })
    i = i + 1
  }
  EnergySpectrum::from_lines(lines).normalize()
}

///|
/// Returns the photon count represented by a spectrum and a source rate.
pub fn spectrum_photon_rate(
  spectrum : EnergySpectrum,
  source_rate_per_second : Double,
) -> Double {
  source_rate_per_second.max(0.0) * spectrum.normalize().total_probability
}

///|
/// Computes the energy emission rate of a spectrum.
pub fn spectrum_energy_rate(
  spectrum : EnergySpectrum,
  source_rate_per_second : Double,
) -> Double {
  spectrum.mean_energy() *
  spectrum_photon_rate(spectrum, source_rate_per_second)
}

///|
/// Returns energy-weighted probabilities for a spectrum.
pub fn energy_weighted_probabilities(
  spectrum : EnergySpectrum,
) -> Array[(Double, Double)] {
  let normalized = spectrum.normalize()
  let denominator = normalized.mean_energy().max(1.0e-30)
  normalized.lines.map(line => {
    (line.energy, line.probability * line.energy / denominator)
  })
}

///|
/// Computes the variance of discrete photon energies.
pub fn spectrum_energy_variance(spectrum : EnergySpectrum) -> Double {
  let normalized = spectrum.normalize()
  let mean = normalized.mean_energy()
  let mut variance = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    let difference = normalized.lines[i].energy - mean
    variance = variance +
      normalized.lines[i].probability * difference * difference
    i = i + 1
  }
  variance
}

///|
/// Returns the relative spectral width.
pub fn spectrum_energy_cv(spectrum : EnergySpectrum) -> Double {
  safe_ratio(
    spectrum_energy_variance(spectrum).sqrt(),
    spectrum.mean_energy().abs(),
  )
}

///|
/// Propagates a spectrum through a homogeneous material.
pub fn attenuate_spectrum(
  spectrum : EnergySpectrum,
  material : Material,
  thickness_cm : Double,
) -> EnergySpectrum {
  let lines = spectrum.normalize().lines.map(line => {
    energy: line.energy,
    probability: line.probability *
    @math.exp(-material.get_total_mu(line.energy) * thickness_cm.max(0.0)),
  })
  EnergySpectrum::from_lines(lines).normalize()
}

///|
/// Computes the surviving fraction of a spectrum after shielding.
pub fn spectrum_survival_fraction(
  spectrum : EnergySpectrum,
  material : Material,
  thickness_cm : Double,
) -> Double {
  let normalized = spectrum.normalize()
  let mut value = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    value = value +
      normalized.lines[i].probability *
      @math.exp(
        -material.get_total_mu(normalized.lines[i].energy) *
        thickness_cm.max(0.0),
      )
    i = i + 1
  }
  value
}

///|
/// Computes a response table for a detector and source spectrum.
pub fn spectrum_detector_table(
  spectrum : EnergySpectrum,
  detector : DetectorModel,
  material : Material,
  distance_cm : Double,
) -> Array[DetectorResponse] {
  spectrum.normalize().lines.map(line => {
    detector_response(detector, material, line.energy, distance_cm)
  })
}

///|
/// Returns the spectrum-weighted detector efficiency.
pub fn spectrum_detector_efficiency(
  spectrum : EnergySpectrum,
  detector : DetectorModel,
  material : Material,
  distance_cm : Double,
) -> Double {
  let normalized = spectrum.normalize()
  let responses = spectrum_detector_table(
    normalized, detector, material, distance_cm,
  )
  let mut total = 0.0
  let mut i = 0
  while i < responses.length() {
    total = total +
      normalized.lines[i].probability * responses[i].full_energy_efficiency
    i = i + 1
  }
  total
}

///|
/// Returns a compact spectrum processing summary.
pub fn spectrum_processing_summary(spectrum : EnergySpectrum) -> String {
  let normalized = spectrum.normalize()
  "lines=" +
  normalized.lines.length().to_string() +
  ",mean_energy=" +
  normalized.mean_energy().to_string() +
  ",energy_cv=" +
  spectrum_energy_cv(normalized).to_string() +
  ",total_probability=" +
  normalized.total_probability.to_string()
}
