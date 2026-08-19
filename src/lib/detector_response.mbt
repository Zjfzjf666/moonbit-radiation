// Detector response, spectrum binning, and count-rate correction models.

///|
/// Creates a generic scintillator detector model.
pub fn DetectorModel::scintillator(
  name : String,
  thickness_cm : Double,
  active_area_cm2 : Double,
) -> DetectorModel {
  {
    name,
    kind: DetectorKind::Scintillator,
    density: 3.67,
    thickness_cm: thickness_cm.max(0.0),
    active_area_cm2: active_area_cm2.max(0.0),
    resolution_fwhm_mev: 0.07,
    efficiency_scale: 1.0,
    dead_time_seconds: 1.0e-6,
  }
}

///|
/// Creates a high-resolution semiconductor detector model.
pub fn DetectorModel::germanium(
  name : String,
  thickness_cm : Double,
  active_area_cm2 : Double,
) -> DetectorModel {
  {
    name,
    kind: DetectorKind::Semiconductor,
    density: 5.32,
    thickness_cm: thickness_cm.max(0.0),
    active_area_cm2: active_area_cm2.max(0.0),
    resolution_fwhm_mev: 0.002,
    efficiency_scale: 1.0,
    dead_time_seconds: 2.0e-6,
  }
}

///|
/// Creates an ionization-chamber detector model.
pub fn DetectorModel::ion_chamber(
  name : String,
  thickness_cm : Double,
  active_area_cm2 : Double,
) -> DetectorModel {
  {
    name,
    kind: DetectorKind::IonChamber,
    density: 0.0012,
    thickness_cm: thickness_cm.max(0.0),
    active_area_cm2: active_area_cm2.max(0.0),
    resolution_fwhm_mev: 0.12,
    efficiency_scale: 0.75,
    dead_time_seconds: 0.0,
  }
}

///|
/// Returns whether a detector descriptor is physically usable.
pub fn DetectorModel::valid(self : DetectorModel) -> Bool {
  self.thickness_cm >= 0.0 &&
  self.active_area_cm2 >= 0.0 &&
  self.density > 0.0 &&
  self.efficiency_scale >= 0.0
}

///|
/// Creates an inclusive energy window.
pub fn EnergyWindow::new(
  lower_mev : Double,
  upper_mev : Double,
  label : String,
) -> EnergyWindow {
  {
    lower_mev: lower_mev.min(upper_mev),
    upper_mev: lower_mev.max(upper_mev),
    label,
  }
}

///|
/// Returns the width of an energy window.
pub fn EnergyWindow::width(self : EnergyWindow) -> Double {
  (self.upper_mev - self.lower_mev).max(0.0)
}

///|
/// Tests whether an energy lies inside an energy window.
pub fn EnergyWindow::contains(self : EnergyWindow, energy_mev : Double) -> Bool {
  energy_mev >= self.lower_mev && energy_mev <= self.upper_mev
}

///|
/// Estimates intrinsic full-energy efficiency from a material attenuation.
pub fn intrinsic_efficiency(
  detector : DetectorModel,
  material : Material,
  energy_mev : Double,
) -> Double {
  if !detector.valid() || energy_mev <= 0.0 {
    0.0
  } else {
    let attenuation = material.get_total_mu(energy_mev) * detector.thickness_cm
    clamp_probability(
      detector.efficiency_scale * (1.0 - @math.exp(-attenuation)),
    )
  }
}

///|
/// Estimates geometric efficiency for a circular active area.
pub fn geometric_efficiency(
  detector : DetectorModel,
  distance_cm : Double,
) -> Double {
  if distance_cm <= 0.0 {
    1.0
  } else {
    let radius = (detector.active_area_cm2 / @math.PI).sqrt()
    clamp_probability(circular_detector_fraction(radius, distance_cm))
  }
}

///|
/// Estimates the energy resolution sigma from detector FWHM.
pub fn detector_resolution_sigma(
  detector : DetectorModel,
  energy_mev : Double,
) -> Double {
  if detector.resolution_fwhm_mev <= 0.0 {
    0.0
  } else {
    let scale = if energy_mev <= 0.0 { 1.0 } else { (energy_mev / 1.0).sqrt() }
    detector.resolution_fwhm_mev * scale / 2.3548200450309493
  }
}

///|
/// Returns a complete detector response for one incident energy.
pub fn detector_response(
  detector : DetectorModel,
  material : Material,
  energy_mev : Double,
  distance_cm : Double,
) -> DetectorResponse {
  let intrinsic = intrinsic_efficiency(detector, material, energy_mev)
  let geometric = geometric_efficiency(detector, distance_cm)
  {
    energy_mev,
    intrinsic_efficiency: intrinsic,
    geometric_efficiency: geometric,
    full_energy_efficiency: intrinsic * geometric,
    resolution_sigma_mev: detector_resolution_sigma(detector, energy_mev),
  }
}

///|
/// Computes the probability mass of a Gaussian peak in an energy window.
pub fn gaussian_window_probability(
  mean_mev : Double,
  sigma_mev : Double,
  window : EnergyWindow,
) -> Double {
  if sigma_mev <= 0.0 {
    if window.contains(mean_mev) {
      1.0
    } else {
      0.0
    }
  } else {
    clamp_probability(
      normal_cdf((window.upper_mev - mean_mev) / sigma_mev) -
      normal_cdf((window.lower_mev - mean_mev) / sigma_mev),
    )
  }
}

///|
/// Creates equally spaced spectrum bins.
pub fn BinnedSpectrum::new(
  minimum_mev : Double,
  maximum_mev : Double,
  bins : Int,
) -> BinnedSpectrum {
  let count = if bins <= 0 { 1 } else { bins }
  let lower = minimum_mev.min(maximum_mev)
  let upper = minimum_mev.max(maximum_mev)
  let width = (upper - lower) / count.to_double()
  let values = []
  let mut i = 0
  while i < count {
    values.push({
      lower_mev: lower + i.to_double() * width,
      upper_mev: lower + (i + 1).to_double() * width,
      counts: 0.0,
      weighted_energy: 0.0,
    })
    i = i + 1
  }
  { bins: values, live_time_seconds: 0.0, real_time_seconds: 0.0 }
}

///|
/// Returns the bin index containing an energy.
pub fn BinnedSpectrum::index_at(
  self : BinnedSpectrum,
  energy_mev : Double,
) -> Int? {
  if self.bins.length() == 0 ||
    energy_mev < self.bins[0].lower_mev ||
    energy_mev > self.bins[self.bins.length() - 1].upper_mev {
    None
  } else {
    let mut i = 0
    while i < self.bins.length() {
      if energy_mev >= self.bins[i].lower_mev &&
        (energy_mev < self.bins[i].upper_mev || i == self.bins.length() - 1) {
        return Some(i)
      }
      i = i + 1
    }
    None
  }
}

///|
/// Adds a weighted event to an energy bin.
pub fn BinnedSpectrum::add(
  self : BinnedSpectrum,
  energy_mev : Double,
  weight : Double,
) -> Unit {
  match self.index_at(energy_mev) {
    Some(index) => {
      self.bins[index].counts = self.bins[index].counts + weight
      self.bins[index].weighted_energy = self.bins[index].weighted_energy +
        energy_mev * weight
    }
    None => ()
  }
}

///|
/// Adds every line of a spectrum with a common source weight.
pub fn BinnedSpectrum::add_spectrum(
  self : BinnedSpectrum,
  spectrum : EnergySpectrum,
  weight : Double,
) -> Unit {
  let mut i = 0
  while i < spectrum.lines.length() {
    self.add(spectrum.lines[i].energy, spectrum.lines[i].probability * weight)
    i = i + 1
  }
}

///|
/// Returns the total number of weighted counts.
pub fn BinnedSpectrum::total_counts(self : BinnedSpectrum) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < self.bins.length() {
    total = total + self.bins[i].counts
    i = i + 1
  }
  total
}

///|
/// Returns the weighted mean energy of the binned spectrum.
pub fn BinnedSpectrum::mean_energy(self : BinnedSpectrum) -> Double {
  let mut energy = 0.0
  let mut counts = 0.0
  let mut i = 0
  while i < self.bins.length() {
    energy = energy + self.bins[i].weighted_energy
    counts = counts + self.bins[i].counts
    i = i + 1
  }
  safe_ratio(energy, counts)
}

///|
/// Returns counts per second using live time.
pub fn BinnedSpectrum::rate(self : BinnedSpectrum) -> Double {
  safe_ratio(self.total_counts(), self.live_time_seconds)
}

///|
/// Returns a copy of bin centers and counts.
pub fn BinnedSpectrum::profile(
  self : BinnedSpectrum,
) -> Array[(Double, Double)] {
  let result = []
  let mut i = 0
  while i < self.bins.length() {
    let bin = self.bins[i]
    result.push(((bin.lower_mev + bin.upper_mev) * 0.5, bin.counts))
    i = i + 1
  }
  result
}

///|
/// Converts incident line intensities to a detector spectrum.
pub fn simulate_detector_spectrum(
  detector : DetectorModel,
  material : Material,
  spectrum : EnergySpectrum,
  distance_cm : Double,
  histories : Double,
  minimum_mev : Double,
  maximum_mev : Double,
  bins : Int,
) -> BinnedSpectrum {
  let result = BinnedSpectrum::new(minimum_mev, maximum_mev, bins)
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    let response = detector_response(
      detector,
      material,
      line.energy,
      distance_cm,
    )
    let expected = histories.max(0.0) *
      line.probability *
      response.full_energy_efficiency
    result.add(line.energy, expected)
    i = i + 1
  }
  result.real_time_seconds = 1.0
  result.live_time_seconds = (1.0 -
  detector.dead_time_seconds * result.total_counts()).max(0.0)
  result
}

///|
/// Applies a Gaussian energy resolution to a single line across bins.
pub fn spread_line_into_spectrum(
  result : BinnedSpectrum,
  energy_mev : Double,
  counts : Double,
  sigma_mev : Double,
) -> Unit {
  let mut i = 0
  while i < result.bins.length() {
    let window = EnergyWindow::new(
      result.bins[i].lower_mev,
      result.bins[i].upper_mev,
      "bin",
    )
    let probability = gaussian_window_probability(energy_mev, sigma_mev, window)
    let contribution = counts * probability
    result.bins[i].counts = result.bins[i].counts + contribution
    result.bins[i].weighted_energy = result.bins[i].weighted_energy +
      contribution * energy_mev
    i = i + 1
  }
}

///|
/// Applies Gaussian broadening to every line in a source spectrum.
pub fn broaden_detector_spectrum(
  detector : DetectorModel,
  spectrum : EnergySpectrum,
  histories : Double,
  minimum_mev : Double,
  maximum_mev : Double,
  bins : Int,
) -> BinnedSpectrum {
  let result = BinnedSpectrum::new(minimum_mev, maximum_mev, bins)
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    let count = histories.max(0.0) * line.probability
    spread_line_into_spectrum(
      result,
      line.energy,
      count,
      detector_resolution_sigma(detector, line.energy),
    )
    i = i + 1
  }
  result.real_time_seconds = 1.0
  result.live_time_seconds = 1.0
  result
}

///|
/// Corrects a measured count rate for a non-paralyzable dead time.
pub fn correct_nonparalyzable_rate(
  measured_rate : Double,
  dead_time_seconds : Double,
) -> Double {
  if measured_rate <= 0.0 {
    0.0
  } else if dead_time_seconds <= 0.0 {
    measured_rate
  } else {
    let denominator = 1.0 - measured_rate * dead_time_seconds
    if denominator <= 1.0e-12 {
      1.0e300
    } else {
      measured_rate / denominator
    }
  }
}

///|
/// Corrects a measured count rate for a paralyzable dead time.
pub fn correct_paralyzable_rate(
  measured_rate : Double,
  dead_time_seconds : Double,
) -> Double {
  if measured_rate <= 0.0 {
    0.0
  } else if dead_time_seconds <= 0.0 {
    measured_rate
  } else {
    let mut estimate = measured_rate
    let mut i = 0
    while i < 20 {
      estimate = measured_rate * @math.exp(estimate * dead_time_seconds)
      i = i + 1
    }
    estimate
  }
}

///|
/// Applies a dead-time model to a measured rate.
pub fn correct_dead_time(
  rate : Double,
  dead_time_seconds : Double,
  model : DeadTimeModel,
) -> Double {
  match model {
    DeadTimeModel::NonParalyzable =>
      correct_nonparalyzable_rate(rate, dead_time_seconds)
    DeadTimeModel::Paralyzable =>
      correct_paralyzable_rate(rate, dead_time_seconds)
  }
}

///|
/// Builds a Poisson count summary from gross and background acquisitions.
pub fn count_summary(
  gross_counts : Double,
  background_counts : Double,
  live_time_seconds : Double,
) -> CountSummary {
  let gross = gross_counts.max(0.0)
  let background = background_counts.max(0.0)
  let net = (gross - background).max(0.0)
  let sigma = (gross + background).sqrt()
  {
    gross_counts: gross,
    background_counts: background,
    net_counts: net,
    live_time_seconds: live_time_seconds.max(0.0),
    count_rate_per_second: safe_ratio(net, live_time_seconds),
    standard_deviation: sigma,
  }
}

///|
/// Returns the minimum detectable net count at a confidence multiplier.
pub fn minimum_detectable_counts(
  background_counts : Double,
  confidence_multiplier : Double,
) -> Double {
  confidence_multiplier.abs() * background_counts.max(0.0).sqrt()
}

///|
/// Returns a simple minimum detectable activity estimate.
pub fn minimum_detectable_activity(
  background_counts : Double,
  confidence_multiplier : Double,
  live_time_seconds : Double,
  efficiency : Double,
) -> Double {
  safe_ratio(
    minimum_detectable_counts(background_counts, confidence_multiplier),
    live_time_seconds.max(0.0) * efficiency.max(0.0),
  )
}

///|
/// Converts a channel index to energy with a quadratic calibration.
pub fn channel_to_energy(
  channel : Double,
  coefficients : Array[Double],
) -> Double {
  evaluate_polynomial(coefficients, channel)
}

///|
/// Inverts a monotonic channel calibration with bisection.
pub fn energy_to_channel(
  energy_mev : Double,
  coefficients : Array[Double],
  lower_channel : Double,
  upper_channel : Double,
) -> Double {
  bisect_root(
    channel => channel_to_energy(channel, coefficients) - energy_mev,
    lower_channel,
    upper_channel,
    1.0e-8,
    80,
  )
}

///|
/// Counts events inside an energy window from binned data.
pub fn counts_in_window(
  spectrum : BinnedSpectrum,
  window : EnergyWindow,
) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < spectrum.bins.length() {
    let bin = spectrum.bins[i]
    let overlap = (bin.upper_mev.min(window.upper_mev) -
    bin.lower_mev.max(window.lower_mev)).max(0.0)
    let width = bin.upper_mev - bin.lower_mev
    if width > 0.0 {
      total = total + bin.counts * overlap / width
    }
    i = i + 1
  }
  total
}

///|
/// Returns a response table over an energy grid.
pub fn detector_response_table(
  detector : DetectorModel,
  material : Material,
  energies : Array[Double],
  distance_cm : Double,
) -> Array[DetectorResponse] {
  let result = []
  let mut i = 0
  while i < energies.length() {
    result.push(detector_response(detector, material, energies[i], distance_cm))
    i = i + 1
  }
  result
}

///|
/// Returns a compact detector model description.
pub fn detector_summary(detector : DetectorModel) -> String {
  detector.name +
  ",thickness_cm=" +
  detector.thickness_cm.to_string() +
  ",area_cm2=" +
  detector.active_area_cm2.to_string() +
  ",dead_time_s=" +
  detector.dead_time_seconds.to_string()
}
