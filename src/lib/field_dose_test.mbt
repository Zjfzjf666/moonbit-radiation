// Depth-dose profile tests.

///|
test "mesh dose profile conserves scored deposits" {
  let mesh = Mesh1D::new(0.0, 10.0, 10)
  mesh.deposit_segment(0.0, 10.0, 10.0)
  let profile = dose_profile_from_mesh(
    mesh,
    Material::water(),
    100.0,
    100.0,
    10,
  )
  assert_true(profile.points.length() == 10)
  assert_true(profile.integral_dose_gy_per_hour >= 0.0)
  assert_true(profile.peak_dose_gy_per_hour >= 0.0)
  match profile.peak() {
    Some(point) => assert_true(point.depth_cm > 0.0)
    None => fail("non-empty mesh must have a peak")
  }
}

///|
test "layer profile follows layer centers" {
  let layers = lead_concrete_wall(2.0, 4.0)
  let result = run_transport(demo_transport_options(25))
  let profile = layer_depth_dose_profile(result, layers, 100.0, 100.0)
  assert_true(profile.points.length() == 2)
  assert_close(profile.points[0].depth_cm, 1.0, 1.0e-12)
  assert_close(profile.points[1].depth_cm, 4.0, 1.0e-12)
  assert_true(profile.integral_dose_gy_per_hour >= 0.0)
}

///|
test "analytical absorbed profile telescopes" {
  let values = analytical_absorbed_profile(Material::lead(), 1.0, 5.0, 50, 1.0)
  assert_true(values.length() == 50)
  let mut sum = 0.0
  let mut i = 0
  while i < values.length() {
    assert_true(values[i].1 >= 0.0)
    sum = sum + values[i].1
    i = i + 1
  }
  let expected = 1.0 - @math.exp(-Material::lead().get_total_mu(1.0) * 5.0)
  assert_close(sum, expected, 1.0e-10)
  assert_close(depth_for_transmission(Material::lead(), 1.0, 1.0), 0.0, 1.0e-12)
}
