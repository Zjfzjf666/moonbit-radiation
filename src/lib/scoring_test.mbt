// Scoring and workload-sizing tests.

///|
test "energy balance accounts for all derived terms" {
  let result = run_transport(demo_transport_options(50))
  let balance = energy_balance(result, 1.25)
  assert_true(balance.incident_mev >= 0.0)
  assert_true(balance.transmitted_mev >= 0.0)
  assert_true(balance.deposited_mev >= 0.0)
  assert_true(balance.escaped_mev >= 0.0)
  assert_true(balance.passed)
  assert_true(balance.relative_residual.abs() <= 1.0e-9)
}

///|
test "quality metrics distinguish valid and malformed results" {
  let layers = lead_concrete_wall(1.0, 2.0)
  let result = run_transport(demo_transport_options(40))
  let quality = quality_metrics(result, layers, 1.25)
  assert_true(quality.probability_conservation)
  assert_true(quality.geometry_valid)
  assert_true(quality.tally_dimensions_valid)
  assert_true(quality.errors == 0)
  let malformed = TransportResult::{
    histories: 1,
    transmitted: 0,
    absorbed: 0,
    backscattered: 0,
    cutoff: 0,
    transmission_fraction: 2.0,
    transmission_sem: 0.0,
    mean_transmitted_energy: 0.0,
    mean_deposited_energy: 0.0,
    energy_deposition: [0.0],
    interaction_tallies: [],
    recorded_histories: [],
  }
  let bad_quality = quality_metrics(malformed, layers, 1.25)
  assert_true(!bad_quality.probability_conservation)
  assert_true(bad_quality.errors > 0)
}

///|
test "interaction scoring fractions are normalized" {
  let result = run_transport(demo_transport_options(80))
  let mut i = 0
  while i < result.interaction_tallies.length() {
    let fractions = interaction_fractions(result.interaction_tallies[i])
    let sum = fractions.0 + fractions.1 + fractions.2
    if result.event_count_at(i) > 0 {
      assert_close(sum, 1.0, 1.0e-12)
    } else {
      assert_close(sum, 0.0, 1.0e-12)
    }
    assert_true(real_collision_ratio(result, i) >= 0.0)
    i = i + 1
  }
  assert_true(total_virtual_collisions(result) >= 0)
  let depositions = layer_deposition_fractions(result)
  assert_true(depositions.length() == result.energy_deposition.length())
}

///|
test "workload controls protect small and large requests" {
  let layers = lead_concrete_wall(2.0, 5.0)
  assert_true(estimated_step_limit(layers, 1.25, 0.1) >= 16)
  assert_true(choose_batch_count(0, 10, 10) == 1)
  assert_true(choose_batch_count(100, 10, 20) == 5)
  assert_close(mean_batch_size(100, 4), 25.0, 1.0e-12)
  assert_close(
    source_path_in_stack(layers, Vector3::new(0.0, 0.0, 1.0)),
    7.0,
    1.0e-12,
  )
  assert_close(
    source_path_in_stack(layers, Vector3::new(0.0, 0.0, 0.0)),
    0.0,
    1.0e-12,
  )
  assert_true(expected_collision_count(layers, 1.25) > 0.0)
  assert_close(cutoff_survival_weight(0.0, 0.1), 0.0, 1.0e-12)
  assert_close(cutoff_survival_weight(1.0, 0.1), 1.0, 1.0e-12)
  let options = demo_transport_options(10)
  assert_true(transport_configuration_text(options).contains("histories=10"))
  assert_true(transport_cost_proxy(layers, 1.25, 10) > 0)
}
