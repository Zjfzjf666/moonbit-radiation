// Transport engine, conservation, and invalid-input regression tests.

///|
test "legacy runner handles non-divisible batches" {
  let config = MCConfig::{
    source_energy: 0.662,
    layers: [ShieldingLayer::new(Material::lead(), 0.5)],
    num_histories: 17,
    batch_count: 5,
    seed: 123456L,
    record_histories: true,
  }
  let result = run_simulation(config)
  assert_close(result.terminal_fraction(), 1.0, 1.0e-10)
  assert_true(result.energy_deposition.length() == 1)
  assert_true(result.histories.length() <= 20)
  assert_true(result.transmission_sem >= 0.0)
  assert_true(audit_mc_result(result))
}

///|
test "legacy runner rejects invalid configurations safely" {
  let empty_layers = MCConfig::{
    source_energy: 1.0,
    layers: [],
    num_histories: 10,
    batch_count: 2,
    seed: 1L,
    record_histories: false,
  }
  let result = run_simulation(empty_layers)
  assert_true(result.energy_deposition.length() == 0)
  assert_close(result.terminal_fraction(), 0.0, 1.0e-12)
  let invalid_batch = empty_layers.with_histories(10).with_batches(0)
  let batch_result = run_simulation({
    source_energy: 1.0,
    layers: [ShieldingLayer::new(Material::lead(), 1.0)],
    num_histories: 3,
    batch_count: 0,
    seed: 1L,
    record_histories: false,
  })
  assert_true(batch_result.histories.length() == 0)
  ignore(invalid_batch)
}

///|
test "extended runner clips boundaries and reports tallies" {
  let source = SourceConfig::pencil(
    EnergySpectrum::mono(0.662),
    Vector3::zero(),
    Vector3::new(0.0, 0.0, 1.0),
  )
  let options = TransportOptions::defaults(source, lead_concrete_wall(0.5, 1.0))
    .with_histories(120)
    .with_step_limit(2000)
  let result = run_transport(options)
  assert_true(result.histories == 120)
  assert_close(result.terminal_fraction(), 1.0, 1.0e-12)
  assert_true(result.energy_deposition.length() == 2)
  assert_true(result.interaction_tallies.length() == 2)
  assert_true(
    result.transmission_fraction >= 0.0 && result.transmission_fraction <= 1.0,
  )
  assert_true(audit_transport_result(result))
  let report = audit_transport(result)
  assert_true(report.passed)
  assert_true(result.event_count_at(0) >= 0)
  assert_true(result.collision_count_at(1) >= result.event_count_at(1))
}

///|
test "extended runner records history paths" {
  let options = demo_transport_options(40).with_cutoff(0.01)
  let result = run_transport(options)
  assert_true(result.recorded_histories.length() <= 3)
  if result.recorded_histories.length() > 0 {
    let history = result.recorded_histories[0]
    assert_true(history.initial_energy > 0.0)
    assert_true(history.final_energy >= 0.0)
    assert_true(history.path_length >= 0.0)
    assert_true(history.deposited_energy >= 0.0)
    assert_true(result.history_by_id(history.id) is Some(_))
  }
  let paths = result.path_statistics()
  assert_true(paths.count() == result.recorded_histories.length())
  assert_true(
    result.maximum_deposition_layer().0 < result.energy_deposition.length(),
  )
}

///|
test "validation catches all critical input boundaries" {
  let bad_energy = try {
    validate_energy(0.0)
    false
  } catch {
    _ => true
  }
  assert_true(bad_energy)
  let bad_layer = try {
    validate_layer(ShieldingLayer::{
      material: Material::lead(),
      thickness: -1.0,
    })
    false
  } catch {
    _ => true
  }
  assert_true(bad_layer)
  let bad_spectrum = try {
    validate_spectrum(EnergySpectrum::empty())
    false
  } catch {
    _ => true
  }
  assert_true(bad_spectrum)
}

///|
test "transport merges independent results" {
  let first = run_transport(demo_transport_options(20).with_histories(20))
  let second = run_transport(
    demo_transport_options(20).with_histories(20).with_cutoff(0.002),
  )
  let merged = merge_transport_results(first, second)
  assert_true(merged.histories == 40)
  assert_true(
    merged.transmitted + merged.absorbed + merged.backscattered + merged.cutoff ==
    40,
  )
  assert_true(merged.energy_deposition.length() == 2)
  assert_true(
    merged.transmission_fraction >= 0.0 && merged.transmission_fraction <= 1.0,
  )
}

///|
test "variance reduction estimators remain non-negative" {
  let prng = PRNG::new(7L)
  let window = WeightWindow::new(0.1, 1.0)
  let low = apply_weight_window(0.01, window, prng)
  assert_true(low.weight >= 0.0)
  assert_true(low.split_count >= 0)
  let split = apply_weight_window(3.0, window, prng)
  assert_true(split.alive)
  assert_true(split.split_count >= 1)
  assert_true(split.weight <= 1.0)
  let forced = forced_collision_transmission(Material::lead(), 1.0, 2.0)
  assert_true(forced.0 >= 0.0 && forced.0 <= 1.0)
  assert_true(forced.1 >= 0.0 && forced.1 <= 1.0)
  assert_close(forced.0 + forced.1, 1.0, 1.0e-12)
  assert_true(sample_free_path(0.0, 0.5) == 0.0)
  assert_true(sample_free_path(1.0, 0.0) > 0.0)
}
