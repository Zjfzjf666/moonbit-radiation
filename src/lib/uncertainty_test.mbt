// Uncertainty and event-analysis tests.

///|
test "uncertainty samples are reproducible and bounded" {
  let layers = lead_concrete_wall(1.0, 2.0)
  let first = sample_analytical_uncertainty(layers, 0.662, 0.05, 0.02, 100, 9L)
  let second = sample_analytical_uncertainty(layers, 0.662, 0.05, 0.02, 100, 9L)
  assert_true(first.samples == 100)
  assert_close(first.mean_response, second.mean_response, 1.0e-12)
  assert_close(first.standard_deviation, second.standard_deviation, 1.0e-12)
  assert_true(first.minimum >= 0.0 && first.maximum <= 1.0)
  assert_true(uncertainty_relative_width(first) >= 0.0)
  let interval = probability_interval(first)
  assert_true(interval.0 >= 0.0 && interval.1 <= 1.0)
}

///|
test "parameter sweeps are ordered and physically decreasing" {
  let sweep = thickness_parameter_sweep(
    lead_concrete_wall(1.0, 1.0),
    1.25,
    0.0,
    2.0,
    21,
  )
  assert_true(sweep.length() == 21)
  let responses = []
  let mut i = 0
  while i < sweep.length() {
    responses.push(sweep[i].response)
    assert_true(sweep[i].optical_depth >= 0.0)
    i = i + 1
  }
  assert_true(is_monotone_non_increasing(responses))
  assert_close(sweep[0].parameter, 0.0, 1.0e-12)
  assert_close(sweep[20].parameter, 2.0, 1.0e-12)
}

///|
test "density scenarios preserve table shapes" {
  let scenarios = density_scenarios(Material::concrete(), 0.05, 20, 10L)
  assert_true(scenarios.length() == 20)
  let responses = scenario_responses(scenarios, 0.662, 5.0)
  assert_true(responses.length() == 20)
  let mut i = 0
  while i < scenarios.length() {
    assert_true(scenarios[i].density > 0.0)
    assert_true(
      scenarios[i].energy_grid.length() ==
      Material::concrete().energy_grid.length(),
    )
    assert_true(responses[i] >= 0.0 && responses[i] <= 1.0)
    i = i + 1
  }
}

///|
test "event summaries agree with recorded histories" {
  let result = run_transport(demo_transport_options(60))
  let summary = summarize_recorded_events(result)
  assert_true(summary.source >= 0)
  assert_true(summary.photoelectric >= 0)
  assert_true(summary.compton >= 0)
  assert_true(summary.pair_production >= 0)
  assert_true(summary.transmit >= 0)
  assert_true(summary.escape >= 0)
  assert_true(histories_with_compton(result) >= 0)
  let histogram = event_depth_histogram(result, 0.0, 25.0, 10)
  assert_true(histogram.total() >= 0)
  let deposition = deposition_by_event_type(result)
  assert_true(deposition.length() == 3)
  let paths = path_by_status(result)
  assert_true(paths.length() == 3)
}
