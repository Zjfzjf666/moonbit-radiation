// Deterministic interaction sampling and analytic secondary-particle utilities.

///|
/// Returns a normalized interaction probability vector for one energy.
pub fn interaction_probability_vector(
  material : Material,
  energy_mev : Double,
) -> Array[(InteractionType, Double)] {
  let photo = material.get_photoelectric_mu(energy_mev).max(0.0)
  let compton = material.get_compton_mu(energy_mev).max(0.0)
  let pair = material.get_pair_prod_mu(energy_mev).max(0.0)
  let total = photo + compton + pair
  [
    (InteractionType::Photoelectric, safe_ratio(photo, total)),
    (InteractionType::Compton, safe_ratio(compton, total)),
    (InteractionType::PairProduction, safe_ratio(pair, total)),
  ]
}

///|
/// Selects the most likely interaction channel from a material table.
pub fn most_likely_interaction(
  material : Material,
  energy_mev : Double,
) -> InteractionType {
  let probabilities = interaction_probability_vector(material, energy_mev)
  let mut best = InteractionType::Photoelectric
  let mut value = -1.0
  let mut i = 0
  while i < probabilities.length() {
    if probabilities[i].1 > value {
      best = probabilities[i].0
      value = probabilities[i].1
    }
    i = i + 1
  }
  best
}

///|
/// Draws a discrete interaction channel from a reproducible PRNG.
pub fn sample_interaction_channel(
  material : Material,
  energy_mev : Double,
  prng : PRNG,
) -> InteractionType {
  let probabilities = interaction_probability_vector(material, energy_mev)
  let draw = prng.next_double()
  let mut cumulative = 0.0
  let mut i = 0
  while i < probabilities.length() {
    cumulative = cumulative + probabilities[i].1
    if draw <= cumulative {
      return probabilities[i].0
    }
    i = i + 1
  }
  InteractionType::Compton
}

///|
/// Samples interaction channels and returns a stable histogram.
pub fn sample_interaction_histogram(
  material : Material,
  energy_mev : Double,
  samples : Int,
  seed : Int64,
) -> Array[(InteractionType, Int)] {
  let counts = [0, 0, 0]
  let prng = PRNG::new(seed)
  let mut i = 0
  while i < samples.max(0) {
    match sample_interaction_channel(material, energy_mev, prng) {
      InteractionType::Photoelectric => counts[0] = counts[0] + 1
      InteractionType::Compton => counts[1] = counts[1] + 1
      InteractionType::PairProduction => counts[2] = counts[2] + 1
      _ => ()
    }
    i = i + 1
  }
  [
    (InteractionType::Photoelectric, counts[0]),
    (InteractionType::Compton, counts[1]),
    (InteractionType::PairProduction, counts[2]),
  ]
}

///|
/// Computes the expected energy transfer from Compton scattering.
pub fn expected_compton_deposition(
  energy_mev : Double,
  angle_radians : Double,
) -> Double {
  let scattered = compton_scattered_energy(energy_mev, @math.cos(angle_radians))
  (energy_mev - scattered).max(0.0)
}

///|
/// Computes the mean Compton deposition over an angular grid.
pub fn mean_compton_deposition(energy_mev : Double, samples : Int) -> Double {
  let count = samples.max(1)
  let mut total = 0.0
  let mut i = 0
  while i < count {
    let angle = @math.PI * i.to_double() / (count - 1).max(1).to_double()
    total = total + expected_compton_deposition(energy_mev, angle)
    i = i + 1
  }
  total / count.to_double()
}

///|
/// Returns the two annihilation photon energies for a pair event.
pub fn annihilation_lines() -> Array[DecayLine] {
  [{ energy_mev: 0.51099895, intensity: 2.0, label: "annihilation-1" }]
}

///|
/// Computes a secondary photon source from pair-production probability.
pub fn pair_secondary_source(
  material : Material,
  energy_mev : Double,
  intensity : Double,
) -> Array[DecayLine] {
  let probability = pair_production_factor(material, energy_mev)
  annihilation_lines().map(line => {
    ..line,
    intensity: line.intensity * intensity.max(0.0) * probability,
  })
}

///|
/// Returns a line spectrum after energy-dependent attenuation.
pub fn attenuated_lines(
  lines : Array[DecayLine],
  material : Material,
  thickness_cm : Double,
) -> Array[DecayLine] {
  lines.map(line => {
    ..line,
    intensity: line.intensity *
    @math.exp(-material.get_total_mu(line.energy_mev) * thickness_cm.max(0.0)),
  })
}

///|
/// Returns deposited energy from an attenuated line collection.
pub fn attenuated_line_energy(
  lines : Array[DecayLine],
  material : Material,
  thickness_cm : Double,
) -> Double {
  let attenuated = attenuated_lines(lines, material, thickness_cm)
  attenuated.fold(init=0.0, (total, line) => {
    total + line.energy_mev * line.intensity
  })
}

///|
/// Computes a stopping-power table for a charged-particle energy grid.
pub fn stopping_power_table(
  material : Material,
  energies : Array[Double],
) -> Array[(Double, Double)] {
  energies.map(energy => (energy, electron_stopping_power(material, energy)))
}

///|
/// Integrates electron range over a finite energy span.
pub fn integrated_electron_range(
  material : Material,
  minimum_energy : Double,
  maximum_energy : Double,
  samples : Int,
) -> Double {
  let energies = uniform_grid(minimum_energy, maximum_energy, samples)
  let points = energies.map(energy => {
    (energy, electron_range_cm(material, energy))
  })
  integrate_trapezoid(points)
}

///|
/// Returns a compact secondary-physics summary.
pub fn secondary_physics_summary(
  material : Material,
  energy_mev : Double,
) -> String {
  let dominant = match most_likely_interaction(material, energy_mev) {
    InteractionType::Photoelectric => "photoelectric"
    InteractionType::Compton => "compton"
    InteractionType::PairProduction => "pair-production"
    InteractionType::Source => "source"
    InteractionType::Escape => "escape"
    InteractionType::Transmit => "transmit"
  }
  "energy_mev=" +
  energy_mev.to_string() +
  ",dominant=" +
  dominant +
  ",compton_mean_deposition=" +
  mean_compton_deposition(energy_mev, 32).to_string() +
  ",pair_factor=" +
  pair_production_factor(material, energy_mev).to_string()
}
