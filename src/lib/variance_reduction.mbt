// Optional variance-reduction estimators for deep shielding studies.

///|
/// Creates a non-empty weight window.
pub fn WeightWindow::new(minimum : Double, maximum : Double) -> WeightWindow {
  let lo = if minimum > 0.0 { minimum } else { 1.0e-12 }
  let hi = if maximum >= lo { maximum } else { lo }
  { minimum: lo, maximum: hi }
}

///|
/// Creates conservative default variance-reduction settings.
pub fn VarianceReductionConfig::defaults() -> VarianceReductionConfig {
  {
    window: WeightWindow::new(0.05, 1.0),
    russian_roulette: true,
    forced_collision: true,
    survival_biasing: false,
  }
}

///|
/// Applies Russian roulette below the minimum statistical weight and splitting
/// above the maximum weight.
pub fn apply_weight_window(
  weight : Double,
  window : WeightWindow,
  prng : PRNG,
) -> WeightedParticle {
  if weight <= 0.0 {
    return WeightedParticle::{
      alive: false,
      weight: 0.0,
      split_count: 0,
      roulette_probability: 0.0,
    }
  }
  if weight < window.minimum {
    let probability = weight / window.minimum
    if prng.next_double() > probability {
      return WeightedParticle::{
        alive: false,
        weight: 0.0,
        split_count: 0,
        roulette_probability: probability,
      }
    }
    return WeightedParticle::{
      alive: true,
      weight: window.minimum,
      split_count: 1,
      roulette_probability: probability,
    }
  }
  if weight > window.maximum {
    let raw = (weight / window.maximum).floor().to_int()
    let count = if raw < 1 { 1 } else { raw }
    return WeightedParticle::{
      alive: true,
      weight: weight / count.to_double(),
      split_count: count,
      roulette_probability: 1.0,
    }
  }
  WeightedParticle::{
    alive: true,
    weight,
    split_count: 1,
    roulette_probability: 1.0,
  }
}

///|
/// Returns a survival-biased collision weight for a layer.
pub fn survival_bias_weight(
  incoming_weight : Double,
  material : Material,
  energy : Double,
  distance : Double,
) -> Double {
  if incoming_weight <= 0.0 {
    return 0.0
  }
  let attenuation = @math.exp(-material.get_total_mu(energy) * distance)
  let value = incoming_weight * attenuation
  if value < 0.0 {
    0.0
  } else {
    value
  }
}

///|
/// Computes a forced-collision contribution for one homogeneous slab.
pub fn forced_collision_transmission(
  material : Material,
  energy : Double,
  thickness : Double,
) -> (Double, Double) {
  if thickness <= 0.0 {
    return (1.0, 0.0)
  }
  let optical = material.get_total_mu(energy) * thickness
  let transmission = @math.exp(-optical)
  (transmission, 1.0 - transmission)
}

///|
/// Computes forced-collision contributions for every layer.
pub fn forced_collision_layers(
  layers : Array[ShieldingLayer],
  energy : Double,
) -> Array[(Double, Double)] {
  let result = []
  let mut i = 0
  while i < layers.length() {
    result.push(
      forced_collision_transmission(
        layers[i].material,
        energy,
        layers[i].thickness,
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Returns the analog free path distance for a cross section and random draw.
pub fn sample_free_path(total_mu : Double, random : Double) -> Double {
  if total_mu <= 0.0 {
    0.0
  } else {
    let safe = if random <= 1.0e-15 {
      1.0e-15
    } else if random >= 1.0 {
      0.999999999999999
    } else {
      random
    }
    -@math.ln(safe) / total_mu
  }
}

///|
/// Creates an empty weighted estimator.
pub fn WeightedEstimate::new() -> WeightedEstimate {
  {
    histories: 0,
    sum_weight: 0.0,
    sum_weight_squared: 0.0,
    sum_energy: 0.0,
    mean_weight: 0.0,
    standard_error: 0.0,
  }
}

///|
/// Adds one weighted transmission outcome.
pub fn WeightedEstimate::add(
  self : WeightedEstimate,
  weight : Double,
  transmitted_energy : Double,
) -> Unit {
  self.histories = self.histories + 1
  self.sum_weight = self.sum_weight + weight
  self.sum_weight_squared = self.sum_weight_squared + weight * weight
  self.sum_energy = self.sum_energy + transmitted_energy
  self.mean_weight = self.sum_weight / self.histories.to_double()
  if self.histories < 2 {
    self.standard_error = 0.0
  } else {
    let n = self.histories.to_double()
    let variance = (
        self.sum_weight_squared - self.sum_weight * self.sum_weight / n
      ) /
      (n - 1.0)
    self.standard_error = if variance <= 0.0 {
      0.0
    } else {
      variance.sqrt() / n.sqrt()
    }
  }
}

///|
/// Returns the effective sample size of a weighted estimator.
pub fn WeightedEstimate::effective_sample_size(
  self : WeightedEstimate,
) -> Double {
  if self.sum_weight_squared <= 0.0 {
    0.0
  } else {
    self.sum_weight * self.sum_weight / self.sum_weight_squared
  }
}

///|
/// Estimates the zero-variance transmission weight for a stack.
pub fn zero_variance_weight(
  layers : Array[ShieldingLayer],
  energy : Double,
) -> Double {
  LayerStack::from_layers(layers).analytic_transmission(energy)
}
