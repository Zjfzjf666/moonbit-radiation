// High-level workflows that compose the lower-level library primitives.

///|
/// Produces the core analytical metrics for an assembly.
pub fn assess_shielding(
  layers : Array[ShieldingLayer],
  energy : Double,
) -> ShieldingAssessment {
  let stack = LayerStack::from_layers(layers)
  let narrow = stack.analytic_transmission(energy)
  let buildup = stack.analytic_buildup_transmission(energy)
  {
    energy,
    total_thickness: stack.thickness(),
    areal_density: areal_density(layers),
    narrow_transmission: narrow,
    buildup_transmission: buildup,
    buildup_multiplier: if narrow <= 0.0 {
      0.0
    } else {
      buildup / narrow
    },
    optical_depth: stack.optical_depth(energy),
  }
}

///|
/// Computes material metrics against a common transmission target.
pub fn compare_materials(
  materials : Array[Material],
  energy : Double,
  target_transmission : Double,
) -> Array[MaterialMetric] {
  let result = []
  let mut i = 0
  while i < materials.length() {
    let material = materials[i]
    let mu = material.get_total_mu(energy)
    result.push(MaterialMetric::{
      material_name: material.name,
      density: material.density,
      linear_mu: mu,
      hvl: half_value_layer(mu),
      tvl: tenth_value_layer(mu),
      required_thickness: required_material_thickness(
        material, energy, target_transmission,
      ),
    })
    i = i + 1
  }
  result
}

///|
/// Plans a workload from an expected transmission and an absolute SEM target.
pub fn plan_monte_carlo(
  expected_transmission : Double,
  target_sem : Double,
  batches : Int,
  record_histories : Bool,
  memory_history_limit : Int,
) -> MonteCarloPlan {
  let histories = histories_for_sem(expected_transmission, target_sem)
  let count = if batches <= 0 {
    1
  } else if batches > histories && histories > 0 {
    histories
  } else {
    batches
  }
  {
    histories,
    batches: count,
    anticipated_sem: anticipated_transmission_sem(
      expected_transmission, histories,
    ),
    memory_history_limit: if memory_history_limit < 0 {
      0
    } else {
      memory_history_limit
    },
    record_histories,
  }
}

///|
/// Returns a legacy configuration with a requested history count.
pub fn MCConfig::with_histories(self : MCConfig, histories : Int) -> MCConfig {
  { ..self, num_histories: if histories <= 0 { 1 } else { histories } }
}

///|
/// Returns a legacy configuration with a requested batch count.
pub fn MCConfig::with_batches(self : MCConfig, batches : Int) -> MCConfig {
  let safe = if batches <= 0 {
    1
  } else if batches > self.num_histories {
    self.num_histories
  } else {
    batches
  }
  { ..self, batch_count: safe }
}

///|
/// Returns a legacy configuration with a new seed.
pub fn MCConfig::with_seed(self : MCConfig, seed : Int64) -> MCConfig {
  { ..self, seed, }
}

///|
/// Enables or disables compact history recording.
pub fn MCConfig::with_recording(self : MCConfig, recording : Bool) -> MCConfig {
  { ..self, record_histories: recording }
}

///|
/// Returns a transport configuration with a new history count.
pub fn TransportOptions::with_histories(
  self : TransportOptions,
  histories : Int,
) -> TransportOptions {
  let safe = if histories <= 0 { 1 } else { histories }
  let batches = if self.batches > safe { safe } else { self.batches }
  { ..self, histories: safe, batches }
}

///|
/// Returns a transport configuration with an explicit energy cutoff.
pub fn TransportOptions::with_cutoff(
  self : TransportOptions,
  cutoff : Double,
) -> TransportOptions {
  { ..self, energy_cutoff: if cutoff < 0.0 { 0.0 } else { cutoff } }
}

///|
/// Returns a transport configuration with a bounded step limit.
pub fn TransportOptions::with_step_limit(
  self : TransportOptions,
  max_steps : Int,
) -> TransportOptions {
  { ..self, max_steps: if max_steps <= 0 { 1 } else { max_steps } }
}

///|
/// Runs independent legacy replications with deterministically offset seeds.
pub fn repeated_legacy_runs(
  config : MCConfig,
  replications : Int,
) -> Array[MCResult] {
  let result = []
  let count = if replications < 0 { 0 } else { replications }
  let mut i = 0
  while i < count {
    let run_config = config.with_seed(config.seed + i.to_int64() * 7919L)
    result.push(run_simulation(run_config))
    i = i + 1
  }
  result
}

///|
/// Aggregates transmission fractions from independent replications.
pub fn replication_statistics(results : Array[MCResult]) -> OnlineStatistics {
  let stats = OnlineStatistics::new()
  let mut i = 0
  while i < results.length() {
    stats.add(results[i].transmission_fraction)
    i = i + 1
  }
  stats
}
