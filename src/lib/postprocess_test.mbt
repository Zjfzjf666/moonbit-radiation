// Result post-processing and variance-reduction tests.

///|
test "result post-processing is dimensionally stable" {
  let result = run_transport(demo_transport_options(50))
  assert_true(result.terminal_fraction() >= 0.999999)
  assert_true(result.terminal_fraction() <= 1.000001)
  assert_true(result.event_count_at(-1) == 0)
  assert_true(result.collision_count_at(99) == 0)
  assert_true(
    result.maximum_deposition_layer().0 < result.energy_deposition.length(),
  )
  let path = result.path_statistics()
  assert_true(path.count() == result.recorded_histories.length())
  let deposition = result.history_deposition_statistics()
  assert_true(deposition.count() == result.recorded_histories.length())
  assert_true(result.event_type_count(InteractionType::Compton) >= 0)
}

///|
test "merge preserves weighted deposition and counts" {
  let first = run_transport(demo_transport_options(15).with_histories(15))
  let second = run_transport(demo_transport_options(25).with_histories(25))
  let merged = merge_transport_results(first, second)
  assert_true(merged.histories == 40)
  assert_true(
    merged.transmitted + merged.absorbed + merged.backscattered + merged.cutoff ==
    40,
  )
  let mut i = 0
  while i < merged.energy_deposition.length() {
    assert_true(merged.energy_deposition[i] >= 0.0)
    i = i + 1
  }
  assert_true(audit_transport(merged).passed)
}

///|
test "weight windows conserve expected statistical weight" {
  let prng = PRNG::new(2026L)
  let window = WeightWindow::new(0.2, 1.0)
  let mut alive_weight = 0.0
  let mut i = 0
  while i < 500 {
    let outcome = apply_weight_window(0.1, window, prng)
    if outcome.alive {
      alive_weight = alive_weight + outcome.weight
      assert_close(outcome.weight * outcome.roulette_probability, 0.1, 1.0e-12)
    }
    i = i + 1
  }
  assert_true(alive_weight >= 0.0)
  let estimate = WeightedEstimate::new()
  estimate.add(1.0, 0.5)
  estimate.add(0.5, 0.2)
  estimate.add(0.0, 0.0)
  assert_true(estimate.histories == 3)
  assert_true(estimate.mean_weight >= 0.0)
  assert_true(estimate.effective_sample_size() > 0.0)
}

///|
test "forced collision decomposition is complete" {
  let layers = lead_concrete_wall(1.0, 2.0)
  let values = forced_collision_layers(layers, 1.25)
  assert_true(values.length() == 2)
  let mut i = 0
  while i < values.length() {
    assert_true(values[i].0 >= 0.0 && values[i].0 <= 1.0)
    assert_true(values[i].1 >= 0.0 && values[i].1 <= 1.0)
    assert_close(values[i].0 + values[i].1, 1.0, 1.0e-12)
    i = i + 1
  }
  assert_close(
    zero_variance_weight(layers, 1.25),
    LayerStack::from_layers(layers).analytic_transmission(1.25),
    1.0e-12,
  )
}
