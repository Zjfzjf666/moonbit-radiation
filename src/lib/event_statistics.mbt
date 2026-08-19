// Event-level scoring and history diagnostics.

///|
/// Counts interaction events in one recorded history.
pub fn summarize_history(history : TransportHistory) -> EventSummary {
  let summary = EventSummary::{
    source: 0,
    photoelectric: 0,
    compton: 0,
    pair_production: 0,
    transmit: 0,
    escape: 0,
  }
  let mut i = 0
  while i < history.events.length() {
    match history.events[i].interaction {
      InteractionType::Source => summary.source = summary.source + 1
      InteractionType::Photoelectric =>
        summary.photoelectric = summary.photoelectric + 1
      InteractionType::Compton => summary.compton = summary.compton + 1
      InteractionType::PairProduction =>
        summary.pair_production = summary.pair_production + 1
      InteractionType::Transmit => summary.transmit = summary.transmit + 1
      InteractionType::Escape => summary.escape = summary.escape + 1
    }
    i = i + 1
  }
  summary
}

///|
/// Counts all events in the recorded portion of a result.
pub fn summarize_recorded_events(result : TransportResult) -> EventSummary {
  let summary = EventSummary::{
    source: 0,
    photoelectric: 0,
    compton: 0,
    pair_production: 0,
    transmit: 0,
    escape: 0,
  }
  let mut i = 0
  while i < result.recorded_histories.length() {
    let current = summarize_history(result.recorded_histories[i])
    summary.source = summary.source + current.source
    summary.photoelectric = summary.photoelectric + current.photoelectric
    summary.compton = summary.compton + current.compton
    summary.pair_production = summary.pair_production + current.pair_production
    summary.transmit = summary.transmit + current.transmit
    summary.escape = summary.escape + current.escape
    i = i + 1
  }
  summary
}

///|
/// Builds a histogram of interaction depths from recorded events.
pub fn event_depth_histogram(
  result : TransportResult,
  lower : Double,
  upper : Double,
  bins : Int,
) -> Histogram {
  let histogram = Histogram::new(lower, upper, bins)
  let mut i = 0
  while i < result.recorded_histories.length() {
    let events = result.recorded_histories[i].events
    let mut j = 0
    while j < events.length() {
      histogram.add(events[j].position.z)
      j = j + 1
    }
    i = i + 1
  }
  histogram
}

///|
/// Sums deposition by explicit physical interaction channel.
pub fn deposition_by_event_type(
  result : TransportResult,
) -> Array[(InteractionType, Double)] {
  let mut photoelectric = 0.0
  let mut compton = 0.0
  let mut pair = 0.0
  let mut i = 0
  while i < result.recorded_histories.length() {
    let events = result.recorded_histories[i].events
    let mut j = 0
    while j < events.length() {
      match events[j].interaction {
        InteractionType::Photoelectric =>
          photoelectric = photoelectric + events[j].deposited_energy
        InteractionType::Compton =>
          compton = compton + events[j].deposited_energy
        InteractionType::PairProduction =>
          pair = pair + events[j].deposited_energy
        _ => ()
      }
      j = j + 1
    }
    i = i + 1
  }
  [
    (InteractionType::Photoelectric, photoelectric),
    (InteractionType::Compton, compton),
    (InteractionType::PairProduction, pair),
  ]
}

///|
/// Returns the total path length of recorded histories by terminal status.
pub fn path_by_status(
  result : TransportResult,
) -> Array[(ParticleStatus, Double)] {
  let mut transmitted = 0.0
  let mut absorbed = 0.0
  let mut backscattered = 0.0
  let mut i = 0
  while i < result.recorded_histories.length() {
    let history = result.recorded_histories[i]
    match history.status {
      ParticleStatus::Transmitted =>
        transmitted = transmitted + history.path_length
      ParticleStatus::Absorbed => absorbed = absorbed + history.path_length
      ParticleStatus::Backscattered =>
        backscattered = backscattered + history.path_length
      ParticleStatus::Active => ()
    }
    i = i + 1
  }
  [
    (ParticleStatus::Transmitted, transmitted),
    (ParticleStatus::Absorbed, absorbed),
    (ParticleStatus::Backscattered, backscattered),
  ]
}

///|
/// Returns the number of recorded histories with at least one Compton event.
pub fn histories_with_compton(result : TransportResult) -> Int {
  let mut count = 0
  let mut i = 0
  while i < result.recorded_histories.length() {
    let events = result.recorded_histories[i].events
    let mut j = 0
    let mut found = false
    while j < events.length() {
      if events[j].interaction == InteractionType::Compton {
        found = true
      }
      j = j + 1
    }
    if found {
      count = count + 1
    }
    i = i + 1
  }
  count
}
