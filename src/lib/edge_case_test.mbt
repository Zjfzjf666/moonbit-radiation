// Expanded edge-case matrix for public APIs.

///|
test "zero and negative scalar inputs stay finite" {
  assert_close(exponential_attenuation(1.0, 0.0, 10.0), 1.0, 1.0e-12)
  assert_close(half_value_layer(0.0), 0.0, 1.0e-12)
  assert_close(tenth_value_layer(-1.0), 0.0, 1.0e-12)
  assert_close(oblique_slab_path(-1.0, 1.0), 0.0, 1.0e-12)
  assert_close(oblique_slab_path(1.0, 0.0), 0.0, 1.0e-12)
  assert_close(inverse_square_fluence(1.0, 0.0), 0.0, 1.0e-12)
  assert_close(inverse_square_fluence(-1.0, 2.0), 0.0, 1.0e-12)
  assert_close(
    point_source_shielded_fluence(1.0, 0.0, Material::lead(), 1.0, 1.0),
    0.0,
    1.0e-12,
  )
  assert_close(
    required_material_thickness(Material::air(), 1.0, 0.0),
    0.0,
    1.0e-12,
  )
  assert_close(
    linear_mu_mm(Material::lead(), -1.0),
    linear_mu_mm(Material::lead(), 0.01),
    1.0e-12,
  )
}

///|
test "invalid scan ranges are normalized" {
  let config = EnergyScanConfig::new(-1.0, -2.0, 0, true)
  assert_true(config.minimum_energy > 0.0)
  assert_true(config.maximum_energy > config.minimum_energy)
  assert_true(config.samples >= 2)
  let grid = energy_grid(config)
  assert_true(grid.length() == config.samples)
  let curve = scan_energy_response([], config)
  assert_true(curve.length() == config.samples)
  assert_close(curve.minimum_transmission, 1.0, 1.0e-12)
  assert_close(curve.maximum_transmission, 1.0, 1.0e-12)
  assert_close(interpolate_curve(curve, -10.0), 1.0, 1.0e-12)
}

///|
test "empty arrays do not panic public query methods" {
  let empty_stack = LayerStack::from_layers([])
  assert_true(empty_stack.layer(0) is None)
  assert_true(empty_stack.material_at(0.0) is None)
  assert_true(
    empty_stack.next_boundary(Vector3::zero(), Vector3::new(0.0, 0.0, 1.0))
    is None,
  )
  assert_close(empty_stack.thickness_weighted_density(), 0.0, 1.0e-12)
  let empty_curve = EnergyCurve::{
    points: [],
    minimum_transmission: 0.0,
    maximum_transmission: 0.0,
  }
  assert_true(empty_curve.nearest(1.0) is None)
  assert_true(empty_curve.first_below(0.5) is None)
  assert_close(empty_curve.integral(), 0.0, 1.0e-12)
  assert_close(interpolate_curve(empty_curve, 1.0), 0.0, 1.0e-12)
  let empty_spectrum = EnergySpectrum::empty()
  assert_close(spectrum_weighted_transmission([], empty_spectrum), 0.0, 1.0e-12)
  assert_close(spectrum_quantile(empty_spectrum, 0.5), 0.0, 1.0e-12)
}

///|
test "mesh constructors repair reversed ranges" {
  let mesh = Mesh1D::new(2.0, 1.0, -3)
  assert_true(mesh.start == 0.0 && mesh.end == 1.0)
  assert_true(mesh.cells() == 1)
  mesh.deposit(0.5, 2.0)
  assert_close(mesh.total_score(), 2.0, 1.0e-12)
  let mesh2 = Mesh2D::new(1.0, 0.0, 2.0, 1.0, -1, 0)
  assert_true(mesh2.cells_x == 1 && mesh2.cells_y == 1)
  mesh2.deposit(0.5, 0.5, 1.0)
  assert_close(mesh2.total_score(), 1.0, 1.0e-12)
}

///|
test "box and cylinder miss cases are explicit" {
  let miss_box = ray_box_interval(
    Vector3::new(3.0, 0.0, 0.0),
    Vector3::new(0.0, 1.0, 0.0),
    Vector3::new(-1.0, -1.0, -1.0),
    Vector3::new(1.0, 1.0, 1.0),
  )
  assert_true(!miss_box.intersects)
  let tangent = CylinderGeometry::new(
    1.0,
    2.0,
    Vector3::zero(),
    Vector3::new(0.0, 0.0, 1.0),
  ).ray_interval(Vector3::new(-2.0, 1.0, 0.0), Vector3::new(1.0, 0.0, 0.0))
  assert_true(tangent.intersects)
  let parallel = CylinderGeometry::new(
    1.0,
    2.0,
    Vector3::zero(),
    Vector3::new(0.0, 0.0, 1.0),
  ).ray_interval(Vector3::new(2.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0))
  assert_true(!parallel.intersects)
}

///|
test "history limits and step limits terminate safely" {
  let options = demo_transport_options(5).with_step_limit(1)
  let result = run_transport(options)
  assert_true(result.histories == 5)
  assert_true(result.cutoff >= 0)
  assert_true(
    result.transmitted + result.absorbed + result.backscattered + result.cutoff ==
    5,
  )
  let none = demo_transport_options(5)
  let result_none = run_transport({
    ..none,
    record_histories: false,
    history_limit: 0,
  })
  assert_true(result_none.recorded_histories.length() == 0)
}
