// Post-transport scoring, history reduction, and batch diagnostics.

///|
/// Returns the total number of recorded interaction events.
pub fn total_transport_events(histories : Array[TransportHistory]) -> Int {
  histories.fold(init=0, (total, history) => total + history.events.length())
}

///|
/// Returns all deposited energies from recorded histories.
pub fn history_deposition_values(
  histories : Array[TransportHistory],
) -> Array[Double] {
  histories.map(history => history.deposited_energy)
}

///|
/// Returns all path lengths from recorded histories.
pub fn history_path_values(
  histories : Array[TransportHistory],
) -> Array[Double] {
  histories.map(history => history.path_length)
}

///|
/// Computes a confidence interval for recorded deposition values.
pub fn history_deposition_interval(
  histories : Array[TransportHistory],
) -> ConfidenceInterval {
  statistics_of(history_deposition_values(histories)).confidence_interval()
}

///|
/// Computes a confidence interval for recorded path lengths.
pub fn history_path_interval(
  histories : Array[TransportHistory],
) -> ConfidenceInterval {
  statistics_of(history_path_values(histories)).confidence_interval()
}

///|
/// Returns histories with at least one event of a requested interaction type.
pub fn histories_with_interaction(
  histories : Array[TransportHistory],
  interaction : InteractionType,
) -> Array[TransportHistory] {
  let result = []
  let mut i = 0
  while i < histories.length() {
    let mut matched = false
    let mut j = 0
    while j < histories[i].events.length() {
      if histories[i].events[j].interaction == interaction {
        matched = true
      }
      j = j + 1
    }
    if matched {
      result.push(histories[i])
    }
    i = i + 1
  }
  result
}

///|
/// Counts events by interaction type.
pub fn event_interaction_histogram(
  histories : Array[TransportHistory],
) -> Array[(InteractionType, Int)] {
  [
    (
      InteractionType::Source,
      histories_with_interaction(histories, InteractionType::Source).length(),
    ),
    (
      InteractionType::Photoelectric,
      histories_with_interaction(histories, InteractionType::Photoelectric).length(),
    ),
    (
      InteractionType::Compton,
      histories_with_interaction(histories, InteractionType::Compton).length(),
    ),
    (
      InteractionType::PairProduction,
      histories_with_interaction(histories, InteractionType::PairProduction).length(),
    ),
    (
      InteractionType::Escape,
      histories_with_interaction(histories, InteractionType::Escape).length(),
    ),
    (
      InteractionType::Transmit,
      histories_with_interaction(histories, InteractionType::Transmit).length(),
    ),
  ]
}

///|
/// Scores recorded deposition events onto a three-dimensional mesh.
pub fn score_history_events(
  mesh : Mesh3D,
  histories : Array[TransportHistory],
  scale : Double,
) -> Unit {
  let factor = scale.max(0.0)
  let mut i = 0
  while i < histories.length() {
    let history = histories[i]
    let mut j = 0
    while j < history.events.length() {
      let event = history.events[j]
      mesh.deposit(event.position, event.deposited_energy * factor)
      j = j + 1
    }
    i = i + 1
  }
}

///|
/// Scores each recorded history independently into one mesh.
pub fn score_history_meshes(
  minimum : Vector3,
  maximum : Vector3,
  cells_x : Int,
  cells_y : Int,
  cells_z : Int,
  histories : Array[TransportHistory],
) -> Array[Mesh3D] {
  let result = []
  let mut i = 0
  while i < histories.length() {
    let mesh = Mesh3D::new(minimum, maximum, cells_x, cells_y, cells_z)
    score_history_events(mesh, [histories[i]], 1.0)
    result.push(mesh)
    i = i + 1
  }
  result
}

///|
/// Extracts a depth profile from recorded events.
pub fn event_depth_profile(
  histories : Array[TransportHistory],
  bins : Int,
  maximum_depth_cm : Double,
) -> Array[(Double, Double)] {
  let count = bins.max(1)
  let values = Array::make(count, 0.0)
  let depth = maximum_depth_cm.max(1.0e-12)
  let mut i = 0
  while i < histories.length() {
    let mut j = 0
    while j < histories[i].events.length() {
      let event = histories[i].events[j]
      let index = (event.position.z / depth * count.to_double())
        .floor()
        .to_int()
        .min(count - 1)
        .max(0)
      values[index] = values[index] + event.deposited_energy
      j = j + 1
    }
    i = i + 1
  }
  let result = []
  i = 0
  while i < count {
    result.push(((i.to_double() + 0.5) * depth / count.to_double(), values[i]))
    i = i + 1
  }
  result
}

///|
/// Merges event streams in history-id order.
pub fn merge_history_streams(
  first : Array[TransportHistory],
  second : Array[TransportHistory],
) -> Array[TransportHistory] {
  let result = first.copy()
  let mut i = 0
  while i < second.length() {
    result.push(second[i])
    i = i + 1
  }
  let mut a = 0
  while a < result.length() {
    let mut best = a
    let mut b = a + 1
    while b < result.length() {
      if result[b].id < result[best].id {
        best = b
      }
      b = b + 1
    }
    let temporary = result[a]
    result[a] = result[best]
    result[best] = temporary
    a = a + 1
  }
  result
}

///|
/// Computes transmission and deposition statistics from a result's histories.
pub fn result_history_diagnostics(result : TransportResult) -> String {
  let deposition = history_deposition_interval(result.recorded_histories)
  let path = history_path_interval(result.recorded_histories)
  "recorded=" +
  result.recorded_histories.length().to_string() +
  ",events=" +
  total_transport_events(result.recorded_histories).to_string() +
  ",deposition_mean=" +
  deposition.mean.to_string() +
  ",path_mean=" +
  path.mean.to_string()
}

///|
/// Estimates the score efficiency of a transport result.
pub fn score_efficiency(result : TransportResult) -> Double {
  let histories = result.histories.to_double().max(1.0)
  let variance = result.transmission_sem * result.transmission_sem * histories
  safe_ratio(
    result.transmission_fraction * (1.0 - result.transmission_fraction),
    variance.max(1.0e-30),
  )
}

///|
/// Returns a stable batch mean array from independent transport results.
pub fn batch_transmission_means(
  results : Array[TransportResult],
) -> Array[Double] {
  results.map(result => result.transmission_fraction)
}

///|
/// Computes a batch-based convergence report.
pub fn batch_convergence_report(
  results : Array[TransportResult],
  relative_limit : Double,
) -> ConfidenceInterval {
  let interval = confidence_from_batches(batch_transmission_means(results))
  ignore(relative_limit)
  interval
}

///|
/// Returns a transport result scaled to a source history rate.
pub fn scale_transport_result(
  result : TransportResult,
  source_rate_per_second : Double,
) -> TransportResult {
  let factor = source_rate_per_second.max(0.0)
  {
    ..result,
    energy_deposition: result.energy_deposition.map(value => value * factor),
    mean_deposited_energy: result.mean_deposited_energy * factor,
    mean_transmitted_energy: result.mean_transmitted_energy,
  }
}

///|
/// Produces a compact post-transport QA summary.
pub fn transport_advanced_summary(result : TransportResult) -> String {
  "histories=" +
  result.histories.to_string() +
  ",events=" +
  total_transport_events(result.recorded_histories).to_string() +
  ",efficiency=" +
  score_efficiency(result).to_string() +
  ",conservation=" +
  history_conservation_gate(result).to_string()
}
