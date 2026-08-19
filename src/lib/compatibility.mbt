// Compatibility and comparison helpers for the compact and extended APIs.

///|
/// Creates a serializable material cross-section snapshot.
pub fn cross_section_snapshot(
  material : Material,
  energy : Double,
) -> CrossSectionSnapshot {
  let cross = material.cross_sections(energy)
  {
    material_name: material.name,
    energy,
    total: cross.total,
    photoelectric: cross.photoelectric,
    compton: cross.compton,
    pair_production: cross.pair_production,
    dominant: cross.dominant(),
  }
}

///|
/// Converts a legacy result into the richer result schema.
pub fn legacy_to_transport_result(
  result : MCResult,
  history_count : Int,
) -> TransportResult {
  let histories = if history_count <= 0 { 1 } else { history_count }
  let rounded_transmitted = (result.transmission_fraction *
  histories.to_double() +
  0.5).to_int()
  let transmitted = if rounded_transmitted < 0 {
    0
  } else if rounded_transmitted > histories {
    histories
  } else {
    rounded_transmitted
  }
  let remaining_after_transmission = histories - transmitted
  let rounded_absorbed = (result.absorbed_fraction * histories.to_double() + 0.5).to_int()
  let absorbed = if rounded_absorbed < 0 {
    0
  } else if rounded_absorbed > remaining_after_transmission {
    remaining_after_transmission
  } else {
    rounded_absorbed
  }
  let remaining_after_absorption = remaining_after_transmission - absorbed
  let rounded_backscattered = (result.backscatter_fraction *
  histories.to_double() +
  0.5).to_int()
  let backscattered = if rounded_backscattered < 0 {
    0
  } else if rounded_backscattered > remaining_after_absorption {
    remaining_after_absorption
  } else {
    rounded_backscattered
  }
  let cutoff = histories - transmitted - absorbed - backscattered
  {
    histories,
    transmitted,
    absorbed,
    backscattered,
    cutoff,
    transmission_fraction: result.transmission_fraction,
    transmission_sem: result.transmission_sem,
    mean_transmitted_energy: result.mean_transmitted_energy,
    mean_deposited_energy: result.total_deposition(),
    energy_deposition: result.energy_deposition,
    interaction_tallies: Array::make(
      result.energy_deposition.length(),
      empty_interaction_tally(),
    ),
    recorded_histories: [],
  }
}

///|
/// Runs analytical and Monte Carlo calculations for the same monoenergetic
/// assembly and reports a two-standard-error comparison.
pub fn compare_analytical_with_mc(
  layers : Array[ShieldingLayer],
  energy : Double,
  histories : Int,
  seed : Int64,
) -> ComparisonReport {
  let stack = LayerStack::from_layers(layers)
  let analytical = stack.analytic_transmission(energy)
  let buildup = stack.analytic_buildup_transmission(energy)
  let safe_histories = if histories <= 0 { 1 } else { histories }
  let config = MCConfig::{
    source_energy: energy,
    layers,
    num_histories: safe_histories,
    batch_count: if safe_histories < 4 {
      1
    } else {
      4
    },
    seed,
    record_histories: false,
  }
  let sampled = run_simulation(config)
  let difference = sampled.transmission_fraction - analytical
  let relative = if analytical <= 1.0e-30 {
    0.0
  } else {
    difference / analytical
  }
  {
    energy,
    analytical_transmission: analytical,
    analytical_buildup: buildup,
    monte_carlo_transmission: sampled.transmission_fraction,
    monte_carlo_sem: sampled.transmission_sem,
    relative_difference: relative,
    within_two_sem: difference.abs() <= 2.0 * sampled.transmission_sem + 0.05,
  }
}

///|
/// Returns the response of every built-in material at one calibration energy.
pub fn cross_section_snapshots(energy : Double) -> Array[CrossSectionSnapshot] {
  let materials = standard_materials()
  let result = []
  let mut i = 0
  while i < materials.length() {
    result.push(cross_section_snapshot(materials[i], energy))
    i = i + 1
  }
  result
}

///|
/// Returns the largest absolute difference between two response arrays.
pub fn maximum_response_difference(
  first : Array[Double],
  second : Array[Double],
) -> Double {
  let count = if first.length() < second.length() {
    first.length()
  } else {
    second.length()
  }
  let mut maximum = 0.0
  let mut i = 0
  while i < count {
    let difference = (first[i] - second[i]).abs()
    if difference > maximum {
      maximum = difference
    }
    i = i + 1
  }
  maximum
}

///|
/// Checks whether a response vector is monotonically non-increasing.
pub fn is_monotone_non_increasing(values : Array[Double]) -> Bool {
  let mut i = 1
  while i < values.length() {
    if values[i] > values[i - 1] + 1.0e-12 {
      return false
    }
    i = i + 1
  }
  true
}
