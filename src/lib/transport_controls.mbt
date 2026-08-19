// Workload sizing and transport-control calculations.

///|
/// Estimates a conservative number of tentative tracking steps from optical
/// depth and a safety multiplier.
pub fn estimated_step_limit(
  layers : Array[ShieldingLayer],
  energy : Double,
  safety_multiplier : Double,
) -> Int {
  let optical = LayerStack::from_layers(layers).optical_depth(energy)
  let multiplier = if safety_multiplier < 1.0 { 1.0 } else { safety_multiplier }
  let estimate = (optical + 1.0) * multiplier * 4.0
  let result = estimate.ceil().to_int()
  if result < 16 {
    16
  } else {
    result
  }
}

///|
/// Chooses a batch count that keeps each batch above a minimum size.
pub fn choose_batch_count(
  histories : Int,
  requested : Int,
  minimum_batch : Int,
) -> Int {
  if histories <= 0 {
    1
  } else {
    let requested_safe = if requested <= 0 { 1 } else { requested }
    let minimum = if minimum_batch <= 0 { 1 } else { minimum_batch }
    let maximum = (histories / minimum).max(1)
    if requested_safe > maximum {
      maximum
    } else {
      requested_safe
    }
  }
}

///|
/// Returns the mean number of histories per batch.
pub fn mean_batch_size(histories : Int, batches : Int) -> Double {
  if histories <= 0 || batches <= 0 {
    0.0
  } else {
    histories.to_double() / batches.to_double()
  }
}

///|
/// Estimates a binomial standard error before running a transport job.
pub fn estimated_transmission_error(
  expected_transmission : Double,
  histories : Int,
) -> Double {
  anticipated_transmission_sem(expected_transmission, histories)
}

///|
/// Estimates a source path through a slab at an incidence direction.
pub fn source_path_in_stack(
  layers : Array[ShieldingLayer],
  direction : Vector3,
) -> Double {
  let cosine = direction.z.abs()
  if cosine <= 1.0e-12 {
    0.0
  } else {
    LayerStack::from_layers(layers).thickness() / cosine
  }
}

///|
/// Estimates expected real collisions under a homogeneous maximum cross
/// section, useful for choosing a step limit.
pub fn expected_collision_count(
  layers : Array[ShieldingLayer],
  energy : Double,
) -> Double {
  let stack = LayerStack::from_layers(layers)
  let maximum = max_total_mu(layers, energy)
  stack.thickness() * maximum
}

///|
/// Computes a survival weight after a cutoff energy is applied.
pub fn cutoff_survival_weight(energy : Double, cutoff : Double) -> Double {
  if energy <= 0.0 || energy <= cutoff {
    0.0
  } else {
    1.0
  }
}

///|
/// Returns the fraction of recorded histories that reached the cutoff.
pub fn cutoff_fraction(result : TransportResult) -> Double {
  if result.histories <= 0 {
    0.0
  } else {
    result.cutoff.to_double() / result.histories.to_double()
  }
}

///|
/// Returns a compact source-and-geometry configuration summary.
pub fn transport_configuration_text(options : TransportOptions) -> String {
  "histories=" +
  options.histories.to_string() +
  ",batches=" +
  options.batches.to_string() +
  ",layers=" +
  options.layers.length().to_string() +
  ",energy_cutoff=" +
  options.energy_cutoff.to_string() +
  ",max_steps=" +
  options.max_steps.to_string() +
  ",record_histories=" +
  options.record_histories.to_string()
}

///|
/// Returns the maximum energy in a source's spectrum.
pub fn source_maximum_energy(source : SourceConfig) -> Double {
  source.spectrum.maximum_energy()
}

///|
/// Returns a source's expected energy before transport.
pub fn source_mean_energy(source : SourceConfig) -> Double {
  source.spectrum.mean_energy()
}

///|
/// Returns true when an event is large enough to score.
pub fn score_energy(energy : Double, cutoff : Double) -> Bool {
  energy > 0.0 && energy >= cutoff
}

///|
/// Computes a simple cost proxy for a transport workload.
pub fn transport_cost_proxy(
  layers : Array[ShieldingLayer],
  energy : Double,
  histories : Int,
) -> Int {
  let steps = estimated_step_limit(layers, energy, 2.0)
  let count = if histories < 0 { 0 } else { histories }
  steps * count
}
