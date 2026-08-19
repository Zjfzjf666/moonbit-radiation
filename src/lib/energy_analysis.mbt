// Energy-response scans and spectrum-weighted analytical estimates.

///|
/// Returns a safe scan configuration with at least two samples.
pub fn EnergyScanConfig::new(
  minimum_energy : Double,
  maximum_energy : Double,
  samples : Int,
  logarithmic : Bool,
) -> EnergyScanConfig {
  let lo = if minimum_energy > 0.0 { minimum_energy } else { 1.0e-3 }
  let hi = if maximum_energy > lo { maximum_energy } else { lo * 10.0 }
  {
    minimum_energy: lo,
    maximum_energy: hi,
    samples: if samples < 2 {
      2
    } else {
      samples
    },
    logarithmic,
  }
}

///|
/// Generates the requested energy grid.
pub fn energy_grid(config : EnergyScanConfig) -> Array[Double] {
  let result = []
  let count = if config.samples < 2 { 2 } else { config.samples }
  let mut i = 0
  while i < count {
    let fraction = i.to_double() / (count - 1).to_double()
    let energy = if config.logarithmic {
      @math.exp(
        @math.ln(config.minimum_energy) * (1.0 - fraction) +
        @math.ln(config.maximum_energy) * fraction,
      )
    } else {
      config.minimum_energy * (1.0 - fraction) +
      config.maximum_energy * fraction
    }
    result.push(energy)
    i = i + 1
  }
  result
}

///|
/// Scans narrow-beam and buildup transmissions for one stack.
pub fn scan_energy_response(
  layers : Array[ShieldingLayer],
  config : EnergyScanConfig,
) -> EnergyCurve {
  let stack = LayerStack::from_layers(layers)
  let energies = energy_grid(config)
  let points = []
  let mut minimum = 1.0
  let mut maximum = 0.0
  let mut i = 0
  while i < energies.length() {
    let energy = energies[i]
    let transmission = stack.analytic_transmission(energy)
    let buildup = stack.analytic_buildup_transmission(energy)
    if transmission < minimum {
      minimum = transmission
    }
    if transmission > maximum {
      maximum = transmission
    }
    points.push(EnergyCurvePoint::{
      energy,
      transmission,
      buildup_transmission: buildup,
      attenuation_db: transmission_to_db(transmission),
    })
    i = i + 1
  }
  {
    points,
    minimum_transmission: if points.length() == 0 {
      0.0
    } else {
      minimum
    },
    maximum_transmission: maximum,
  }
}

///|
/// Returns a curve point by index.
pub fn EnergyCurve::point(self : EnergyCurve, index : Int) -> EnergyCurvePoint? {
  self.points.get(index)
}

///|
/// Returns the number of response samples.
pub fn EnergyCurve::length(self : EnergyCurve) -> Int {
  self.points.length()
}

///|
/// Integrates the narrow-beam transmission over an energy interval using a
/// trapezoidal rule in the sampled coordinate.
pub fn EnergyCurve::integral(self : EnergyCurve) -> Double {
  if self.points.length() < 2 {
    return 0.0
  }
  let mut area = 0.0
  let mut i = 1
  while i < self.points.length() {
    let previous = self.points[i - 1]
    let current = self.points[i]
    area = area +
      (current.energy - previous.energy) *
      (current.transmission + previous.transmission) *
      0.5
    i = i + 1
  }
  area
}

///|
/// Finds the point nearest to an energy.
pub fn EnergyCurve::nearest(
  self : EnergyCurve,
  energy : Double,
) -> EnergyCurvePoint? {
  if self.points.length() == 0 {
    return None
  }
  let mut best = self.points[0]
  let mut distance = (best.energy - energy).abs()
  let mut i = 1
  while i < self.points.length() {
    let candidate = self.points[i]
    let candidate_distance = (candidate.energy - energy).abs()
    if candidate_distance < distance {
      best = candidate
      distance = candidate_distance
    }
    i = i + 1
  }
  Some(best)
}

///|
/// Finds the first sampled energy whose transmission meets a target.
pub fn EnergyCurve::first_below(
  self : EnergyCurve,
  target_transmission : Double,
) -> EnergyCurvePoint? {
  let mut i = 0
  while i < self.points.length() {
    if self.points[i].transmission <= target_transmission {
      return Some(self.points[i])
    }
    i = i + 1
  }
  None
}

///|
/// Computes the spectrum-weighted narrow-beam response.
pub fn spectrum_weighted_transmission(
  layers : Array[ShieldingLayer],
  spectrum : EnergySpectrum,
) -> Double {
  if spectrum.total_probability <= 0.0 {
    return 0.0
  }
  let stack = LayerStack::from_layers(layers)
  let mut value = 0.0
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    value = value + line.probability * stack.analytic_transmission(line.energy)
    i = i + 1
  }
  value / spectrum.total_probability
}

///|
/// Computes a spectrum-weighted buildup response.
pub fn spectrum_weighted_buildup(
  layers : Array[ShieldingLayer],
  spectrum : EnergySpectrum,
) -> Double {
  if spectrum.total_probability <= 0.0 {
    return 0.0
  }
  let stack = LayerStack::from_layers(layers)
  let mut value = 0.0
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    value = value +
      line.probability * stack.analytic_buildup_transmission(line.energy)
    i = i + 1
  }
  value / spectrum.total_probability
}

///|
/// Computes the energy fluence transmitted by a discrete source.
pub fn transmitted_energy_fluence(
  layers : Array[ShieldingLayer],
  spectrum : EnergySpectrum,
  incident_energy_fluence : Double,
) -> Double {
  if spectrum.total_probability <= 0.0 || incident_energy_fluence <= 0.0 {
    return 0.0
  }
  let stack = LayerStack::from_layers(layers)
  let mut value = 0.0
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    value = value +
      line.probability * line.energy * stack.analytic_transmission(line.energy)
    i = i + 1
  }
  incident_energy_fluence * value / spectrum.total_probability
}

///|
/// Returns a finite-difference derivative of a scalar response.
pub fn finite_difference(
  _baseline : Double,
  perturbation : Double,
  baseline_response : Double,
  perturbed_response : Double,
) -> Double {
  if perturbation.abs() <= 1.0e-30 {
    0.0
  } else {
    (perturbed_response - baseline_response) / perturbation
  }
}

///|
/// Returns a relative derivative normalized by the baseline values.
pub fn relative_finite_difference(
  baseline : Double,
  perturbation : Double,
  baseline_response : Double,
  perturbed_response : Double,
) -> Double {
  if baseline.abs() <= 1.0e-30 || baseline_response.abs() <= 1.0e-30 {
    0.0
  } else {
    let absolute = finite_difference(
      baseline, perturbation, baseline_response, perturbed_response,
    )
    absolute * baseline / baseline_response
  }
}

///|
/// Interpolates a response curve at an energy.
pub fn interpolate_curve(curve : EnergyCurve, energy : Double) -> Double {
  if curve.points.length() == 0 {
    return 0.0
  }
  if energy <= curve.points[0].energy {
    return curve.points[0].transmission
  }
  let last = curve.points.length() - 1
  if energy >= curve.points[last].energy {
    return curve.points[last].transmission
  }
  let mut i = 0
  while i < last {
    let left = curve.points[i]
    let right = curve.points[i + 1]
    if energy >= left.energy && energy <= right.energy {
      let t = (energy - left.energy) / (right.energy - left.energy)
      return left.transmission * (1.0 - t) + right.transmission * t
    }
    i = i + 1
  }
  curve.points[last].transmission
}

///|
/// Solves for a thickness using bisection on narrow-beam transmission.
pub fn solve_thickness_for_transmission(
  material : Material,
  energy : Double,
  target_transmission : Double,
  maximum_thickness : Double,
  iterations : Int,
) -> Double {
  let target = clamp_probability(target_transmission)
  if target >= 1.0 {
    return 0.0
  }
  let mut low = 0.0
  let mut high = if maximum_thickness > 0.0 { maximum_thickness } else { 1.0 }
  let mut i = 0
  while i < iterations {
    let middle = (low + high) * 0.5
    let response = @math.exp(-material.get_total_mu(energy) * middle)
    if response > target {
      low = middle
    } else {
      high = middle
    }
    i = i + 1
  }
  high
}
