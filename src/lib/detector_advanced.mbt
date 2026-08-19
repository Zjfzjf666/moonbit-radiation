// Advanced detector spectrum processing and peak-quality metrics.

///|
/// Returns a normalized copy of a spectrum with a requested live time.
pub fn normalize_detector_spectrum(
  spectrum : BinnedSpectrum,
  live_time_seconds : Double,
) -> BinnedSpectrum {
  let factor = if spectrum.total_counts() <= 0.0 {
    1.0
  } else {
    1.0 / spectrum.total_counts()
  }
  let result = {
    ..spectrum,
    bins: spectrum.bins.map(bin => {
      ..bin,
      counts: bin.counts * factor,
      weighted_energy: bin.weighted_energy * factor,
    }),
    live_time_seconds: live_time_seconds.max(0.0),
  }
  result
}

///|
/// Subtracts a constant background from every spectrum bin.
pub fn subtract_constant_background(
  spectrum : BinnedSpectrum,
  background_per_bin : Double,
) -> BinnedSpectrum {
  {
    ..spectrum,
    bins: spectrum.bins.map(bin => {
      ..bin,
      counts: (bin.counts - background_per_bin.max(0.0)).max(0.0),
      weighted_energy: bin.weighted_energy,
    }),
  }
}

///|
/// Estimates a linear background from the first and last bins.
pub fn subtract_linear_background(
  spectrum : BinnedSpectrum,
  edge_bins : Int,
) -> BinnedSpectrum {
  if spectrum.bins.length() == 0 {
    return spectrum
  }
  let count = edge_bins.max(1).min(spectrum.bins.length())
  let left_values = []
  let mut left_index = 0
  while left_index < count {
    left_values.push(spectrum.bins[left_index].counts)
    left_index = left_index + 1
  }
  let left = array_mean(left_values)
  let start = spectrum.bins.length() - count
  let right_values = []
  let mut right_index = start
  while right_index < spectrum.bins.length() {
    right_values.push(spectrum.bins[right_index].counts)
    right_index = right_index + 1
  }
  let right = array_mean(right_values)
  let result = []
  let mut i = 0
  while i < spectrum.bins.length() {
    let fraction = if spectrum.bins.length() <= 1 {
      0.0
    } else {
      i.to_double() / (spectrum.bins.length() - 1).to_double()
    }
    let baseline = left + fraction * (right - left)
    result.push({
      ..spectrum.bins[i],
      counts: (spectrum.bins[i].counts - baseline).max(0.0),
    })
    i = i + 1
  }
  { ..spectrum, bins: result }
}

///|
/// Returns bins that are local maxima above an absolute threshold.
pub fn find_spectrum_peaks(
  spectrum : BinnedSpectrum,
  threshold : Double,
) -> Array[(Double, Double)] {
  let result = []
  let mut i = 0
  while i < spectrum.bins.length() {
    let left = if i == 0 { 0.0 } else { spectrum.bins[i - 1].counts }
    let right = if i + 1 >= spectrum.bins.length() {
      0.0
    } else {
      spectrum.bins[i + 1].counts
    }
    let center = spectrum.bins[i].counts
    if center >= threshold.max(0.0) && center >= left && center >= right {
      result.push(
        (
          (spectrum.bins[i].lower_mev + spectrum.bins[i].upper_mev) * 0.5,
          center,
        ),
      )
    }
    i = i + 1
  }
  result
}

///|
/// Returns the full width at half maximum around a peak index.
pub fn peak_fwhm(spectrum : BinnedSpectrum, index : Int) -> Double {
  if index < 0 || index >= spectrum.bins.length() {
    return 0.0
  }
  let half = spectrum.bins[index].counts * 0.5
  let mut left = index
  while left > 0 && spectrum.bins[left].counts >= half {
    left = left - 1
  }
  let mut right = index
  while right + 1 < spectrum.bins.length() &&
        spectrum.bins[right].counts >= half {
    right = right + 1
  }
  spectrum.bins[right.min(spectrum.bins.length() - 1)].upper_mev -
  spectrum.bins[left].lower_mev
}

///|
/// Computes a peak-to-background ratio from a bin index.
pub fn peak_to_background(
  spectrum : BinnedSpectrum,
  index : Int,
  background_bins : Int,
) -> Double {
  if index < 0 || index >= spectrum.bins.length() {
    return 0.0
  }
  let width = background_bins.max(1)
  let values = []
  let mut i = 0
  while i < spectrum.bins.length() && values.length() < width * 2 {
    if i < index - 1 || i > index + 1 {
      values.push(spectrum.bins[i].counts)
    }
    i = i + 1
  }
  safe_ratio(spectrum.bins[index].counts, array_mean(values))
}

///|
/// Converts a spectrum to an energy-weighted fluence profile.
pub fn energy_weighted_profile(
  spectrum : BinnedSpectrum,
) -> Array[(Double, Double)] {
  let result = []
  let mut i = 0
  while i < spectrum.bins.length() {
    let bin = spectrum.bins[i]
    let center = (bin.lower_mev + bin.upper_mev) * 0.5
    result.push((center, bin.counts * center))
    i = i + 1
  }
  result
}

///|
/// Computes a spectrum's coefficient of variation over non-empty bins.
pub fn spectrum_coefficient_of_variation(spectrum : BinnedSpectrum) -> Double {
  let values = spectrum.bins.map(bin => bin.counts)
  safe_ratio(
    array_variance(values, array_mean(values)).sqrt(),
    array_mean(values).abs(),
  )
}

///|
/// Computes count statistics for a region of interest.
pub fn roi_count_summary(
  spectrum : BinnedSpectrum,
  window : EnergyWindow,
) -> CountSummary {
  let mut counts = 0.0
  let mut i = 0
  while i < spectrum.bins.length() {
    let bin = spectrum.bins[i]
    let center = (bin.lower_mev + bin.upper_mev) * 0.5
    if window.contains(center) {
      counts = counts + bin.counts
    }
    i = i + 1
  }
  {
    gross_counts: counts,
    background_counts: 0.0,
    net_counts: counts,
    live_time_seconds: spectrum.live_time_seconds,
    count_rate_per_second: safe_ratio(counts, spectrum.live_time_seconds),
    standard_deviation: counts.sqrt(),
  }
}

///|
/// Estimates a detection limit from background and confidence multiplier.
pub fn spectrum_detection_limit(
  background_counts : Double,
  confidence_multiplier : Double,
) -> Double {
  background_counts.max(0.0).sqrt() * confidence_multiplier.abs()
}

///|
/// Returns an energy resolution ratio relative to a peak energy.
pub fn relative_peak_resolution(
  fwhm_mev : Double,
  peak_energy_mev : Double,
) -> Double {
  safe_ratio(fwhm_mev.abs(), peak_energy_mev.abs())
}

///|
/// Applies a detector calibration to all bin edges.
pub fn calibrate_spectrum_edges(
  spectrum : BinnedSpectrum,
  calibration : CalibrationResult,
) -> BinnedSpectrum {
  let bins = spectrum.bins.map(bin => {
    let lower = detector_channel_energy(calibration, bin.lower_mev)
    let upper = detector_channel_energy(calibration, bin.upper_mev)
    { ..bin, lower_mev: lower.min(upper), upper_mev: lower.max(upper) }
  })
  { ..spectrum, bins, }
}

///|
/// Merges two spectra with matching bin layouts.
pub fn merge_detector_spectra(
  first : BinnedSpectrum,
  second : BinnedSpectrum,
) -> BinnedSpectrum {
  let count = first.bins.length().min(second.bins.length())
  let bins = []
  let mut i = 0
  while i < count {
    bins.push({
      ..first.bins[i],
      counts: first.bins[i].counts + second.bins[i].counts,
      weighted_energy: first.bins[i].weighted_energy +
      second.bins[i].weighted_energy,
    })
    i = i + 1
  }
  {
    bins,
    live_time_seconds: first.live_time_seconds + second.live_time_seconds,
    real_time_seconds: first.real_time_seconds + second.real_time_seconds,
  }
}

///|
/// Returns a compact spectrum QA summary.
pub fn detector_spectrum_summary(spectrum : BinnedSpectrum) -> String {
  "bins=" +
  spectrum.bins.length().to_string() +
  ",counts=" +
  spectrum.total_counts().to_string() +
  ",mean_energy=" +
  spectrum.mean_energy().to_string() +
  ",rate=" +
  spectrum.rate().to_string() +
  ",quality=" +
  spectrum_quality_gate(spectrum).to_string()
}
