// Regression matrix for the original public API surface.

///|
test "legacy public vector and records are constructible" {
  let particle = Particle::{
    position: Vector3::zero(),
    direction: Vector3::new(0.0, 0.0, 1.0),
    energy: 1.0,
    weight: 1.0,
    status: ParticleStatus::Active,
  }
  assert_true(particle.status == ParticleStatus::Active)
  let step = HistoryStep::{
    position: particle.position,
    energy: particle.energy,
    weight: particle.weight,
    event_type: InteractionType::Source,
  }
  let history = ParticleHistory::{ id: 0, steps: [step] }
  assert_true(history.steps.length() == 1)
  assert_true(history.steps[0].event_type == InteractionType::Source)
}

///|
test "legacy physics functions handle material name aliases" {
  let aliases = [
    "lead", "pb", "iron", "fe", "water", "h2o", "concrete", "air", "other",
  ]
  let mut i = 0
  while i < aliases.length() {
    let value = buildup_factor_taylor(0.5, 1.0, aliases[i])
    assert_true(value >= 0.0)
    i = i + 1
  }
  let layers = [
    ShieldingLayer::new(Material::lead(), 0.1),
    ShieldingLayer::new(Material::iron(), 0.2),
    ShieldingLayer::new(Material::water(), 0.3),
    ShieldingLayer::new(Material::air(), 1.0),
  ]
  assert_true(multi_layer_attenuation(1.0, layers, 0.5) >= 0.0)
  assert_close(multi_layer_attenuation(10.0, [], 0.5), 10.0, 1.0e-12)
}

///|
test "legacy simulation histories have source and terminal events" {
  let config = MCConfig::{
    source_energy: 0.2,
    layers: [ShieldingLayer::new(Material::water(), 0.1)],
    num_histories: 30,
    batch_count: 3,
    seed: 20260819L,
    record_histories: true,
  }
  let result = run_simulation(config)
  let mut i = 0
  while i < result.histories.length() {
    let history = result.histories[i]
    assert_true(history.steps.length() >= 1)
    assert_true(history.steps[0].event_type == InteractionType::Source)
    let last = history.steps[history.steps.length() - 1].event_type
    assert_true(
      last == InteractionType::Transmit ||
      last == InteractionType::Escape ||
      last == InteractionType::Photoelectric ||
      last == InteractionType::PairProduction ||
      last == InteractionType::Compton,
    )
    i = i + 1
  }
  assert_true(result.terminal_fraction() >= 0.999999)
}

///|
test "material interpolation clamps outside table endpoints" {
  let materials = standard_materials()
  let mut i = 0
  while i < materials.length() {
    let low = materials[i].get_total_mu(0.0000001)
    let first = materials[i].get_total_mu(0.01)
    let high = materials[i].get_total_mu(100.0)
    let last = materials[i].get_total_mu(10.0)
    assert_close(low, first, 1.0e-12)
    assert_close(high, last, 1.0e-12)
    i = i + 1
  }
}

///|
test "legacy result energy fields remain finite" {
  let result = run_simulation(small_legacy_config(25, 9001L))
  assert_true(!result.mean_transmitted_energy.is_nan())
  assert_true(!result.transmission_sem.is_nan())
  assert_true(result.total_deposition() >= 0.0)
  assert_true(result.transmission_interval().lower_95 >= 0.0)
  assert_true(result.transmission_interval().upper_95 <= 1.0)
}
