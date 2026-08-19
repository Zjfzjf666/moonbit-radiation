// Additional detector metrics used by spectrum dashboards.

///|
/// Returns detector spectrum counts.
pub fn detector_counts(spectrum : BinnedSpectrum) -> Double {
  spectrum.total_counts()
}

///|
/// Returns detector spectrum rate.
pub fn detector_rate(spectrum : BinnedSpectrum) -> Double {
  spectrum.rate()
}

///|
/// Returns detector spectrum mean energy.
pub fn detector_mean_energy(spectrum : BinnedSpectrum) -> Double {
  spectrum.mean_energy()
}

///|
/// Returns detector bin count.
pub fn detector_bin_count(spectrum : BinnedSpectrum) -> Int {
  spectrum.bins.length()
}

///|
/// Returns detector live time.
pub fn detector_live_time(spectrum : BinnedSpectrum) -> Double {
  spectrum.live_time_seconds
}

///|
/// Returns detector real time.
pub fn detector_real_time(spectrum : BinnedSpectrum) -> Double {
  spectrum.real_time_seconds
}

///|
/// Returns detector spectrum CV.
pub fn detector_cv(spectrum : BinnedSpectrum) -> Double {
  spectrum_coefficient_of_variation(spectrum)
}

///|
/// Returns detector peak count.
pub fn detector_peak_count(
  spectrum : BinnedSpectrum,
  threshold : Double,
) -> Int {
  find_spectrum_peaks(spectrum, threshold).length()
}

///|
/// Returns detector spectrum quality.
pub fn detector_quality(spectrum : BinnedSpectrum) -> Double {
  if spectrum_quality_gate(spectrum) {
    1.0
  } else {
    0.0
  }
}

///|
/// Returns a detector metric line.
pub fn detector_metric_line(spectrum : BinnedSpectrum) -> String {
  "bins=" +
  detector_bin_count(spectrum).to_string() +
  ",counts=" +
  detector_counts(spectrum).to_string() +
  ",rate=" +
  detector_rate(spectrum).to_string() +
  ",quality=" +
  detector_quality(spectrum).to_string()
}
