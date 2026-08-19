// Continuous-spectrum approximations represented as discrete quadrature lines.

///|
/// Creates a bremsstrahlung-like spectrum with Kramers weighting.
pub fn bremsstrahlung_spectrum(
  endpoint_energy : Double,
  filtration : Double,
  samples : Int,
) -> EnergySpectrum {
  let count = if samples < 2 { 2 } else { samples }
  let endpoint = if endpoint_energy > 0.0 { endpoint_energy } else { 1.0 }
  let filter = if filtration < 0.0 { 0.0 } else { filtration }
  let lines = []
  let mut i = 1
  while i <= count {
    let energy = endpoint * i.to_double() / count.to_double()
    let kramers = (endpoint - energy) / (energy + 1.0e-6)
    let transmitted = @math.exp(-filter / (energy * energy + 1.0e-6))
    lines.push(
      EnergyLine::new(
        energy,
        if kramers < 0.0 {
          0.0
        } else {
          kramers * transmitted
        },
      ),
    )
    i = i + 1
  }
  EnergySpectrum::from_lines(lines).normalize()
}

///|
/// Applies a material filter to every discrete spectral line.
pub fn filter_spectrum(
  spectrum : EnergySpectrum,
  material : Material,
  thickness : Double,
) -> EnergySpectrum {
  let lines = []
  let depth = if thickness < 0.0 { 0.0 } else { thickness }
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    let transmission = @math.exp(-material.get_total_mu(line.energy) * depth)
    lines.push(EnergyLine::new(line.energy, line.probability * transmission))
    i = i + 1
  }
  EnergySpectrum::from_lines(lines).normalize()
}

///|
/// Applies a complete shielding stack to a spectrum's line weights.
pub fn transport_spectrum_analytically(
  spectrum : EnergySpectrum,
  layers : Array[ShieldingLayer],
) -> EnergySpectrum {
  let stack = LayerStack::from_layers(layers)
  let lines = []
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    lines.push(
      EnergyLine::new(
        line.energy,
        line.probability * stack.analytic_transmission(line.energy),
      ),
    )
    i = i + 1
  }
  EnergySpectrum::from_lines(lines).normalize()
}

///|
/// Merges two spectra while preserving line order.
pub fn combine_spectra(
  first : EnergySpectrum,
  second : EnergySpectrum,
  first_weight : Double,
  second_weight : Double,
) -> EnergySpectrum {
  let lines = []
  let weight_a = if first_weight < 0.0 { 0.0 } else { first_weight }
  let weight_b = if second_weight < 0.0 { 0.0 } else { second_weight }
  let mut i = 0
  while i < first.lines.length() {
    lines.push(
      EnergyLine::new(
        first.lines[i].energy,
        first.lines[i].probability * weight_a,
      ),
    )
    i = i + 1
  }
  i = 0
  while i < second.lines.length() {
    lines.push(
      EnergyLine::new(
        second.lines[i].energy,
        second.lines[i].probability * weight_b,
      ),
    )
    i = i + 1
  }
  EnergySpectrum::from_lines(lines).normalize()
}

///|
/// Resamples a spectrum to a regular energy grid by nearest-line weighting.
pub fn resample_spectrum(
  spectrum : EnergySpectrum,
  minimum_energy : Double,
  maximum_energy : Double,
  samples : Int,
) -> EnergySpectrum {
  let count = if samples < 2 { 2 } else { samples }
  let lo = if minimum_energy > 0.0 { minimum_energy } else { 1.0e-3 }
  let hi = if maximum_energy > lo { maximum_energy } else { lo }
  let lines = []
  let mut i = 0
  while i < count {
    let fraction = i.to_double() / (count - 1).to_double()
    let energy = lo * (1.0 - fraction) + hi * fraction
    let mut probability = 0.0
    let mut j = 0
    while j < spectrum.lines.length() {
      let distance = (spectrum.lines[j].energy - energy).abs()
      let width = (hi - lo) / count.to_double()
      if distance <= width {
        probability = probability + spectrum.lines[j].probability
      }
      j = j + 1
    }
    lines.push(EnergyLine::new(energy, probability))
    i = i + 1
  }
  EnergySpectrum::from_lines(lines).normalize()
}

///|
/// Returns the cumulative probability at or below an energy.
pub fn cumulative_spectrum_probability(
  spectrum : EnergySpectrum,
  energy : Double,
) -> Double {
  if spectrum.total_probability <= 0.0 {
    return 0.0
  }
  let mut total = 0.0
  let mut i = 0
  while i < spectrum.lines.length() {
    if spectrum.lines[i].energy <= energy {
      total = total + spectrum.lines[i].probability
    }
    i = i + 1
  }
  total / spectrum.total_probability
}

///|
/// Returns a discrete quantile from a spectrum.
pub fn spectrum_quantile(
  spectrum : EnergySpectrum,
  quantile : Double,
) -> Double {
  if spectrum.lines.length() == 0 || spectrum.total_probability <= 0.0 {
    return 0.0
  }
  let target = if quantile < 0.0 {
    0.0
  } else if quantile > 1.0 {
    1.0
  } else {
    quantile
  }
  let normalized = spectrum.normalize()
  let mut cumulative = 0.0
  let mut i = 0
  while i < normalized.lines.length() {
    cumulative = cumulative + normalized.lines[i].probability
    if cumulative >= target {
      return normalized.lines[i].energy
    }
    i = i + 1
  }
  normalized.lines[normalized.lines.length() - 1].energy
}

///|
/// Returns the source energy after an idealized detector threshold.
pub fn threshold_spectrum(
  spectrum : EnergySpectrum,
  threshold : Double,
) -> EnergySpectrum {
  let lines = []
  let cutoff = if threshold < 0.0 { 0.0 } else { threshold }
  let mut i = 0
  while i < spectrum.lines.length() {
    if spectrum.lines[i].energy >= cutoff {
      lines.push(spectrum.lines[i])
    }
    i = i + 1
  }
  EnergySpectrum::from_lines(lines).normalize()
}
