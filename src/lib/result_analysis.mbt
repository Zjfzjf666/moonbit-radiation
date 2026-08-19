// Post-processing helpers for Monte Carlo and transport results.

///|
/// Returns the terminal probability sum of a legacy result.
pub fn MCResult::terminal_fraction(self : MCResult) -> Double {
  self.transmission_fraction +
  self.absorbed_fraction +
  self.backscatter_fraction
}

///|
/// Returns the total energy deposition per incident history.
pub fn MCResult::total_deposition(self : MCResult) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < self.energy_deposition.length() {
    total = total + self.energy_deposition[i]
    i = i + 1
  }
  total
}

///|
/// Returns a transmission confidence interval from the legacy SEM.
pub fn MCResult::transmission_interval(self : MCResult) -> ConfidenceInterval {
  {
    mean: self.transmission_fraction,
    standard_error: self.transmission_sem,
    lower_95: if self.transmission_fraction -
      1.959963984540054 * self.transmission_sem <
      0.0 {
      0.0
    } else {
      self.transmission_fraction - 1.959963984540054 * self.transmission_sem
    },
    upper_95: if self.transmission_fraction +
      1.959963984540054 * self.transmission_sem >
      1.0 {
      1.0
    } else {
      self.transmission_fraction + 1.959963984540054 * self.transmission_sem
    },
    samples: 0,
  }
}

///|
/// Returns the terminal probability sum of an extended result.
pub fn TransportResult::terminal_fraction(self : TransportResult) -> Double {
  if self.histories <= 0 {
    0.0
  } else {
    self.transmitted.to_double() / self.histories.to_double() +
    self.absorbed.to_double() / self.histories.to_double() +
    self.backscattered.to_double() / self.histories.to_double() +
    self.cutoff.to_double() / self.histories.to_double()
  }
}

///|
/// Returns the total number of physical events scored in one layer.
pub fn TransportResult::event_count_at(
  self : TransportResult,
  index : Int,
) -> Int {
  match self.interaction_tallies.get(index) {
    Some(tally) => tally.photoelectric + tally.compton + tally.pair_production
    None => 0
  }
}

///|
/// Returns the number of all collisions including virtual ones.
pub fn TransportResult::collision_count_at(
  self : TransportResult,
  index : Int,
) -> Int {
  match self.interaction_tallies.get(index) {
    Some(tally) => self.event_count_at(index) + tally.virtual_collisions
    None => 0
  }
}

///|
/// Returns all recorded histories with a requested terminal status.
pub fn TransportResult::histories_with_status(
  self : TransportResult,
  status : ParticleStatus,
) -> Array[TransportHistory] {
  let result = []
  let mut i = 0
  while i < self.recorded_histories.length() {
    if self.recorded_histories[i].status == status {
      result.push(self.recorded_histories[i])
    }
    i = i + 1
  }
  result
}

///|
/// Returns one recorded history by identifier.
pub fn TransportResult::history_by_id(
  self : TransportResult,
  id : Int,
) -> TransportHistory? {
  let mut i = 0
  while i < self.recorded_histories.length() {
    if self.recorded_histories[i].id == id {
      return Some(self.recorded_histories[i])
    }
    i = i + 1
  }
  None
}

///|
/// Computes statistics over recorded history path lengths.
pub fn TransportResult::path_statistics(
  self : TransportResult,
) -> OnlineStatistics {
  let stats = OnlineStatistics::new()
  let mut i = 0
  while i < self.recorded_histories.length() {
    stats.add(self.recorded_histories[i].path_length)
    i = i + 1
  }
  stats
}

///|
/// Computes statistics over recorded deposited energies.
pub fn TransportResult::history_deposition_statistics(
  self : TransportResult,
) -> OnlineStatistics {
  let stats = OnlineStatistics::new()
  let mut i = 0
  while i < self.recorded_histories.length() {
    stats.add(self.recorded_histories[i].deposited_energy)
    i = i + 1
  }
  stats
}

///|
/// Counts recorded events of one interaction type.
pub fn TransportResult::event_type_count(
  self : TransportResult,
  interaction : InteractionType,
) -> Int {
  let mut count = 0
  let mut i = 0
  while i < self.recorded_histories.length() {
    let events = self.recorded_histories[i].events
    let mut j = 0
    while j < events.length() {
      if events[j].interaction == interaction {
        count = count + 1
      }
      j = j + 1
    }
    i = i + 1
  }
  count
}

///|
/// Returns the layer index that received the most deposited energy.
pub fn TransportResult::maximum_deposition_layer(
  self : TransportResult,
) -> (Int, Double) {
  let mut index = -1
  let mut value = 0.0
  let mut i = 0
  while i < self.energy_deposition.length() {
    if self.energy_deposition[i] > value {
      index = i
      value = self.energy_deposition[i]
    }
    i = i + 1
  }
  (index, value)
}

///|
/// Combines independent extended results with equal layer dimensions.
pub fn merge_transport_results(
  first : TransportResult,
  second : TransportResult,
) -> TransportResult {
  let total_histories = first.histories + second.histories
  let deposition = Array::make(first.energy_deposition.length(), 0.0)
  let tallies = Array::make(
    first.interaction_tallies.length(),
    empty_interaction_tally(),
  )
  let mut i = 0
  while i < deposition.length() {
    let first_value = first.energy_deposition[i]
    let second_value = match second.energy_deposition.get(i) {
      Some(value) => value
      None => 0.0
    }
    deposition[i] = (
        first_value * first.histories.to_double() +
        second_value * second.histories.to_double()
      ) /
      total_histories.to_double()
    let first_tally = first.interaction_tallies[i]
    let second_tally = match second.interaction_tallies.get(i) {
      Some(value) => value
      None => empty_interaction_tally()
    }
    tallies[i].photoelectric = first_tally.photoelectric +
      second_tally.photoelectric
    tallies[i].compton = first_tally.compton + second_tally.compton
    tallies[i].pair_production = first_tally.pair_production +
      second_tally.pair_production
    tallies[i].virtual_collisions = first_tally.virtual_collisions +
      second_tally.virtual_collisions
    tallies[i].boundary_crossings = first_tally.boundary_crossings +
      second_tally.boundary_crossings
    i = i + 1
  }
  let combined_records = []
  let mut j = 0
  while j < first.recorded_histories.length() {
    combined_records.push(first.recorded_histories[j])
    j = j + 1
  }
  j = 0
  while j < second.recorded_histories.length() {
    combined_records.push(second.recorded_histories[j])
    j = j + 1
  }
  {
    histories: total_histories,
    transmitted: first.transmitted + second.transmitted,
    absorbed: first.absorbed + second.absorbed,
    backscattered: first.backscattered + second.backscattered,
    cutoff: first.cutoff + second.cutoff,
    transmission_fraction: (first.transmitted + second.transmitted).to_double() /
    total_histories.to_double(),
    transmission_sem: 0.0,
    mean_transmitted_energy: if first.transmitted + second.transmitted == 0 {
      0.0
    } else {
      (
        first.mean_transmitted_energy * first.transmitted.to_double() +
        second.mean_transmitted_energy * second.transmitted.to_double()
      ) /
      (first.transmitted + second.transmitted).to_double()
    },
    mean_deposited_energy: (
      first.mean_deposited_energy * first.histories.to_double() +
      second.mean_deposited_energy * second.histories.to_double()
    ) /
    total_histories.to_double(),
    energy_deposition: deposition,
    interaction_tallies: tallies,
    recorded_histories: combined_records,
  }
}
