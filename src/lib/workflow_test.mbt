// High-level workflow, planning, and sensitivity tests.

///|
test "assessment composes analytical metrics" {
  let layers = lead_concrete_wall(2.0, 10.0)
  let assessment = assess_shielding(layers, 1.25)
  assert_close(assessment.total_thickness, 12.0, 1.0e-12)
  assert_close(assessment.areal_density, areal_density(layers), 1.0e-12)
  assert_true(assessment.narrow_transmission >= 0.0)
  assert_true(assessment.narrow_transmission <= 1.0)
  assert_true(assessment.buildup_transmission >= 0.0)
  assert_true(assessment.optical_depth > 0.0)
  assert_true(assessment.buildup_multiplier >= 0.0)
}

///|
test "Monte Carlo planning handles very small targets" {
  let plan = plan_monte_carlo(0.01, 0.001, 20, true, 5)
  assert_true(plan.histories > 0)
  assert_true(plan.batches > 0 && plan.batches <= plan.histories)
  assert_true(plan.anticipated_sem <= 0.001 + 1.0e-10)
  let zero = plan_monte_carlo(0.5, 0.0, 0, false, -1)
  assert_true(zero.histories == 0)
  assert_true(zero.batches == 1)
  assert_true(zero.memory_history_limit == 0)
}

///|
test "configuration builders preserve invariants" {
  let config = small_legacy_config(10, 1L)
  assert_true(config.with_histories(0).num_histories == 1)
  assert_true(config.with_batches(0).batch_count == 1)
  assert_true(config.with_batches(100).batch_count == 10)
  assert_true(config.with_seed(99L).seed == 99L)
  assert_true(config.with_recording(true).record_histories)
  let options = TransportOptions::defaults(
    cobalt_60_pencil_source(),
    lead_concrete_wall(1.0, 2.0),
  )
  assert_true(options.with_histories(0).histories == 1)
  assert_true(options.with_cutoff(-1.0).energy_cutoff == 0.0)
  assert_true(options.with_step_limit(0).max_steps == 1)
}

///|
test "sensitivity derivatives have expected directions" {
  let layers = [ShieldingLayer::new(Material::lead(), 2.0)]
  let thickness = thickness_sensitivity(layers, 1.0, 0, 0.01)
  assert_true(thickness.derivative < 0.0)
  assert_true(thickness.relative_sensitivity < 0.0)
  let energy = energy_sensitivity(layers, 1.0, 0.01)
  assert_true(!energy.derivative.is_nan())
  let report = thickness_sensitivity_report(layers, 1.0, 0.01)
  assert_true(report.points.length() == 1)
  let uncertainty = propagated_uncertainty(report.points, [0.1])
  assert_true(uncertainty >= 0.0)
  let interval = response_interval(report.baseline_response, uncertainty)
  assert_true(interval.0 >= 0.0 && interval.1 <= 1.0)
}

///|
test "response surfaces and solve routines bracket targets" {
  let layers = [ShieldingLayer::new(Material::concrete(), 2.0)]
  let surface = thickness_response_surface(layers, 0.662, [0.0, 0.5, 1.0, 2.0])
  assert_true(surface.length() == 4)
  assert_true(surface[0].1 >= surface[1].1)
  assert_true(surface[1].1 >= surface[2].1)
  let thickness = solve_thickness_for_transmission(
    Material::lead(),
    0.662,
    0.01,
    20.0,
    60,
  )
  let response = @math.exp(-Material::lead().get_total_mu(0.662) * thickness)
  assert_true(response <= 0.01 + 1.0e-8)
  assert_true(histories_for_sem(0.5, 0.01) > 0)
  assert_close(anticipated_transmission_sem(0.0, 100), 0.0, 1.0e-12)
}

///|
test "replicated runs expose reproducible aggregate statistics" {
  let config = small_legacy_config(20, 123L)
  let results = repeated_legacy_runs(config, 3)
  assert_true(results.length() == 3)
  let stats = replication_statistics(results)
  assert_true(stats.count() == 3)
  assert_true(stats.mean() >= 0.0 && stats.mean() <= 1.0)
  let same = repeated_legacy_runs(config, 1)[0]
  let again = repeated_legacy_runs(config, 1)[0]
  assert_close(same.transmission_fraction, again.transmission_fraction, 1.0e-12)
}
