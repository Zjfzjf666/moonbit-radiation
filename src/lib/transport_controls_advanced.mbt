// Advanced transport controls for cutoff, batching, and scoring policy.

///|
/// Returns a transport option set with a stricter energy cutoff.
pub fn with_energy_cutoff(
  options : TransportOptions,
  cutoff_mev : Double,
) -> TransportOptions {
  { ..options, energy_cutoff: cutoff_mev.max(0.0) }
}

///|
/// Returns options with an explicit maximum step budget.
pub fn with_step_budget(
  options : TransportOptions,
  maximum_steps : Int,
) -> TransportOptions {
  { ..options, max_steps: maximum_steps.max(1) }
}

///|
/// Returns options configured for bounded history recording.
pub fn with_history_recording(
  options : TransportOptions,
  limit : Int,
) -> TransportOptions {
  { ..options, record_histories: limit > 0, history_limit: limit.max(0) }
}

///|
/// Returns options with an independently derived seed.
pub fn with_replicate_seed(
  options : TransportOptions,
  replicate_index : Int,
) -> TransportOptions {
  {
    ..options,
    seed: derive_partition_seed(options.seed, replicate_index.max(0)),
  }
}

///|
/// Returns options whose batches are balanced for a new history count.
pub fn resize_transport_options(
  options : TransportOptions,
  histories : Int,
) -> TransportOptions {
  let count = histories.max(1)
  {
    ..options,
    histories: count,
    batches: recommended_batch_count(count, options.batches),
  }
}

///|
/// Returns the history count represented by a batch schedule.
pub fn batch_schedule_total(sizes : Array[Int]) -> Int {
  sizes.fold(init=0, (total, size) => total + size.max(0))
}

///|
/// Validates a batch schedule against a requested history count.
pub fn batch_schedule_valid(sizes : Array[Int], histories : Int) -> Bool {
  sizes.length() > 0 &&
  sizes.all(size => size > 0) &&
  batch_schedule_total(sizes) == histories.max(0)
}

///|
/// Returns the batch index containing a history id.
pub fn batch_index_for_history(sizes : Array[Int], history_id : Int) -> Int? {
  if history_id < 0 {
    return None
  }
  let mut offset = 0
  let mut i = 0
  while i < sizes.length() {
    offset = offset + sizes[i].max(0)
    if history_id < offset {
      return Some(i)
    }
    i = i + 1
  }
  None
}

///|
/// Returns the first history id assigned to a batch.
pub fn first_history_id_for_batch(sizes : Array[Int], batch_index : Int) -> Int {
  let mut total = 0
  let mut i = 0
  while i < sizes.length() && i < batch_index.max(0) {
    total = total + sizes[i].max(0)
    i = i + 1
  }
  total
}

///|
/// Creates transport partitions from a batch schedule.
pub fn partitions_from_schedule(
  sizes : Array[Int],
  seed : Int64,
) -> Array[JobPartition] {
  let result = []
  let total = sizes.length().max(1)
  let mut offset = 0
  let mut i = 0
  while i < sizes.length() {
    result.push({
      index: i,
      total_partitions: total,
      histories: sizes[i].max(0),
      seed: derive_partition_seed(seed, i),
      first_history_id: offset,
    })
    offset = offset + sizes[i].max(0)
    i = i + 1
  }
  result
}

///|
/// Returns a compact score vector for one transport result.
pub fn transport_score_vector(result : TransportResult) -> Array[Double] {
  [
    result.transmission_fraction,
    result.transmission_sem,
    result.mean_transmitted_energy,
    result.mean_deposited_energy,
    result.terminal_fraction(),
  ]
}

///|
/// Computes a scalar score for a transport result.
pub fn transport_scalar_score(
  result : TransportResult,
  weights : Array[Double],
) -> Double {
  let vector = transport_score_vector(result)
  let mut total = 0.0
  let mut i = 0
  while i < vector.length() {
    let weight = if i < weights.length() { weights[i] } else { 1.0 }
    total = total + vector[i] * weight
    i = i + 1
  }
  total
}

///|
/// Returns a result with deposition scores normalized per requested history.
pub fn normalize_result_deposition(result : TransportResult) -> TransportResult {
  let denominator = result.histories.max(1).to_double()
  {
    ..result,
    energy_deposition: result.energy_deposition.map(value => value / denominator),
    mean_deposited_energy: result.mean_deposited_energy / denominator,
  }
}

///|
/// Computes the absolute difference between two result vectors.
pub fn transport_result_distance(
  first : TransportResult,
  second : TransportResult,
) -> Double {
  let a = transport_score_vector(first)
  let b = transport_score_vector(second)
  let mut total = 0.0
  let mut i = 0
  while i < a.length().min(b.length()) {
    let difference = a[i] - b[i]
    total = total + difference * difference
    i = i + 1
  }
  total.sqrt()
}

///|
/// Returns the result with the lower transmission uncertainty.
pub fn select_lower_sem(
  first : TransportResult,
  second : TransportResult,
) -> TransportResult {
  if first.transmission_sem <= second.transmission_sem {
    first
  } else {
    second
  }
}

///|
/// Returns a convergence flag for a sequence of results.
pub fn results_converged(
  results : Array[TransportResult],
  sem_limit : Double,
  distance_limit : Double,
) -> Bool {
  if results.length() < 2 {
    return false
  }
  let mut maximum_distance = 0.0
  let mut i = 1
  while i < results.length() {
    maximum_distance = maximum_distance.max(
      transport_result_distance(results[i - 1], results[i]),
    )
    i = i + 1
  }
  results[results.length() - 1].transmission_sem <= sem_limit.abs() &&
  maximum_distance <= distance_limit.abs()
}

///|
/// Returns a conservative cutoff that preserves a target energy fraction.
pub fn adaptive_energy_cutoff(
  result : TransportResult,
  target_fraction : Double,
) -> Double {
  let fraction = clamp_probability(target_fraction)
  result.mean_transmitted_energy * (1.0 - fraction)
}

///|
/// Builds a cutoff policy from a result and a target fraction.
pub fn cutoff_policy(
  options : TransportOptions,
  result : TransportResult,
  target_fraction : Double,
) -> TransportOptions {
  with_energy_cutoff(options, adaptive_energy_cutoff(result, target_fraction))
}

///|
/// Returns whether a result has acceptable probability bounds.
pub fn result_probability_bounds(result : TransportResult) -> Bool {
  result.transmission_fraction >= 0.0 &&
  result.transmission_fraction <= 1.0 &&
  result.transmission_sem >= 0.0
}

///|
/// Returns a compact transport-control summary.
pub fn transport_control_summary(
  options : TransportOptions,
  result : TransportResult,
) -> String {
  "histories=" +
  options.histories.to_string() +
  ",batches=" +
  options.batches.to_string() +
  ",cutoff_mev=" +
  options.energy_cutoff.to_string() +
  ",steps=" +
  options.max_steps.to_string() +
  ",probabilities=" +
  result_probability_bounds(result).to_string()
}
