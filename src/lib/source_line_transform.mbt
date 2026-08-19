// Source-line transformations for attenuation, filtering, and QA.

///|
/// Sorts source lines by energy.
pub fn sort_decay_lines_by_energy(lines : Array[DecayLine]) -> Array[DecayLine] {
  let remaining = lines.copy()
  let result = []
  while remaining.length() > 0 {
    let mut best = 0
    let mut energy = remaining[0].energy_mev
    let mut i = 1
    while i < remaining.length() {
      if remaining[i].energy_mev < energy {
        best = i
        energy = remaining[i].energy_mev
      }
      i = i + 1
    }
    result.push(remaining[best])
    let _ = remaining.remove(best)
  }
  result
}

///|
/// Normalizes source line intensities after a filter.
pub fn normalize_decay_lines(lines : Array[DecayLine]) -> Array[DecayLine] {
  let total = lines.fold(init=0.0, (sum, line) => sum + line.intensity.max(0.0))
  if total <= 0.0 {
    lines
  } else {
    lines.map(line => { ..line, intensity: line.intensity.max(0.0) / total })
  }
}

///|
/// Filters source lines by a closed energy window.
pub fn filter_decay_lines(
  lines : Array[DecayLine],
  window : EnergyWindow,
) -> Array[DecayLine] {
  lines.filter(line => window.contains(line.energy_mev))
}

///|
/// Applies a material transmission filter to source lines.
pub fn transmit_decay_lines(
  lines : Array[DecayLine],
  material : Material,
  thickness_cm : Double,
) -> Array[DecayLine] {
  lines.map(line => {
    ..line,
    intensity: line.intensity.max(0.0) *
    @math.exp(-material.get_total_mu(line.energy_mev) * thickness_cm.max(0.0)),
  })
}

///|
/// Resamples a line collection onto a requested energy grid.
pub fn resample_decay_lines(
  lines : Array[DecayLine],
  energies : Array[Double],
  tolerance_mev : Double,
) -> Array[DecayLine] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    let mut intensity = 0.0
    let mut label = "grid-" + i.to_string()
    let mut j = 0
    while j < lines.length() {
      if (lines[j].energy_mev - energies[i]).abs() <= tolerance_mev.abs() {
        intensity = intensity + lines[j].intensity
        label = lines[j].label
      }
      j = j + 1
    }
    result.push({ energy_mev: energies[i], intensity, label })
    i = i + 1
  }
  result
}

///|
/// Computes an energy quantile from source lines.
pub fn decay_energy_quantile(
  lines : Array[DecayLine],
  quantile : Double,
) -> Double {
  let sorted = sort_decay_lines_by_energy(lines)
  if sorted.length() == 0 {
    return 0.0
  }
  let index = (clamp_probability(quantile) * (sorted.length() - 1).to_double())
    .round()
    .to_int()
  sorted[index].energy_mev
}

///|
/// Returns a source line quality gate.
pub fn decay_line_quality_gate(lines : Array[DecayLine]) -> QualityGate {
  let mut valid = lines.length() > 0
  let mut i = 0
  while i < lines.length() {
    valid = valid &&
      lines[i].energy_mev > 0.0 &&
      lines[i].intensity >= 0.0 &&
      !lines[i].intensity.is_nan()
    i = i + 1
  }
  make_quality_gate(
    "source-lines",
    valid,
    if valid {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "lines=" + lines.length().to_string(),
  )
}

///|
/// Produces a compact line transformation summary.
pub fn source_line_transform_summary(lines : Array[DecayLine]) -> String {
  "lines=" +
  lines.length().to_string() +
  ",total_intensity=" +
  lines.fold(init=0.0, (sum, line) => sum + line.intensity).to_string() +
  ",median_energy=" +
  decay_energy_quantile(lines, 0.5).to_string()
}
