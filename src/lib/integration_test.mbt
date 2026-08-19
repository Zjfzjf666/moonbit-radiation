// Cross-module integration tests representing practical workflows.

///|
test "analytical plus MC comparison is reproducible" {
  let layers = lead_concrete_wall(1.0, 4.0)
  let first = compare_analytical_with_mc(layers, 0.662, 120, 42L)
  let second = compare_analytical_with_mc(layers, 0.662, 120, 42L)
  assert_close(
    first.analytical_transmission,
    second.analytical_transmission,
    1.0e-12,
  )
  assert_close(
    first.monte_carlo_transmission,
    second.monte_carlo_transmission,
    1.0e-12,
  )
  assert_close(first.monte_carlo_sem, second.monte_carlo_sem, 1.0e-12)
  assert_true(first.analytical_buildup >= first.analytical_transmission)
  assert_true(first.monte_carlo_transmission >= 0.0)
}

///|
test "cross-section snapshot suite is complete" {
  let snapshots = cross_section_snapshots(1.25)
  assert_true(snapshots.length() == 5)
  let mut i = 0
  while i < snapshots.length() {
    assert_true(snapshots[i].energy == 1.25)
    assert_true(snapshots[i].total >= 0.0)
    assert_true(snapshots[i].photoelectric >= 0.0)
    assert_true(snapshots[i].compton >= 0.0)
    assert_true(snapshots[i].pair_production >= 0.0)
    i = i + 1
  }
}

///|
test "response comparison helpers detect monotonicity" {
  assert_true(is_monotone_non_increasing([1.0, 0.8, 0.8, 0.1]))
  assert_true(!is_monotone_non_increasing([1.0, 1.1, 0.1]))
  assert_close(
    maximum_response_difference([1.0, 2.0], [1.1, 1.0]),
    1.0,
    1.0e-12,
  )
  assert_close(maximum_response_difference([], [1.0]), 0.0, 1.0e-12)
}

///|
test "spectrum to dose workflow stays positive" {
  let source = EnergySpectrum::cobalt_60()
  let filtered = filter_spectrum(source, Material::lead(), 0.2)
  let transmitted = transport_spectrum_analytically(
    filtered,
    lead_concrete_wall(1.0, 2.0),
  )
  assert_true(transmitted.total_probability > 0.0)
  assert_true(transmitted.mean_energy() > 0.0)
  let fluence = transmitted_energy_fluence(
    lead_concrete_wall(1.0, 2.0),
    source,
    100.0,
  )
  assert_true(fluence >= 0.0 && fluence <= 100.0 * source.maximum_energy())
}

///|
test "mesh and transport tally can be combined" {
  let mesh = Mesh1D::new(0.0, 10.0, 20)
  let result = run_transport(demo_transport_options(40))
  let mut i = 0
  while i < result.recorded_histories.length() {
    let history = result.recorded_histories[i]
    if history.events.length() > 0 {
      let event = history.events[0]
      mesh.deposit(event.position.z, event.deposited_energy)
    }
    i = i + 1
  }
  assert_true(mesh.total_score() >= 0.0)
  let normalized = normalize_mesh_scores(mesh, result.histories)
  assert_true(normalized.length() == 20)
}

///|
test "material selection and planning are aligned" {
  let ranked = rank_materials(standard_materials(), 1.25)
  let strongest = strongest_material(1.25)
  assert_true(ranked[0].0 == strongest.name)
  let plan = plan_monte_carlo(0.1, 0.02, 8, false, 0)
  assert_true(plan.histories > 0)
  let design = search_materials(standard_materials(), 1.25, 0.1, 10.0, 0.5)
  assert_true(design.candidates_evaluated > 0)
}
