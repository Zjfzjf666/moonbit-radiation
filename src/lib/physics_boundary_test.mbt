// Boundary tests for analytic formulas, units, and angular path corrections.

///|
test "attenuation limits are physically ordered" {
  let material = Material::lead()
  let energies = calibration_energies()
  let mut i = 0
  while i < energies.length() {
    let mu = material.get_total_mu(energies[i])
    let zero = exponential_attenuation(1.0, mu, 0.0)
    let one = exponential_attenuation(1.0, mu, 1.0)
    let two = exponential_attenuation(1.0, mu, 2.0)
    assert_close(zero, 1.0, 1.0e-12)
    assert_true(one <= zero && two <= one)
    assert_true(half_value_layer(mu) >= 0.0)
    assert_true(tenth_value_layer(mu) >= half_value_layer(mu))
    i = i + 1
  }
}

///|
test "oblique path increases optical depth" {
  let layers = lead_concrete_wall(1.0, 2.0)
  let normal = oblique_stack_transmission(layers, 1.25, 1.0)
  let angled = oblique_stack_transmission(layers, 1.25, 0.5)
  let grazing = oblique_stack_transmission(layers, 1.25, 0.1)
  assert_true(normal >= angled)
  assert_true(angled >= grazing)
  assert_close(oblique_stack_transmission(layers, 1.25, -1.0), normal, 1.0e-12)
  assert_close(oblique_stack_transmission(layers, 1.25, 0.0), 0.0, 1.0e-12)
}

///|
test "hvl and tvl round trips" {
  let mus = [0.01, 0.1, 0.5, 1.0, 10.0]
  let mut i = 0
  while i < mus.length() {
    let hvl = half_value_layer(mus[i])
    let tvl = tenth_value_layer(mus[i])
    assert_close(@math.exp(-mus[i] * hvl), 0.5, 1.0e-12)
    assert_close(@math.exp(-mus[i] * tvl), 0.1, 1.0e-12)
    assert_close(
      transmission_from_hvls(hvls_from_transmission(0.25)),
      0.25,
      1.0e-12,
    )
    i = i + 1
  }
}

///|
test "buildup is neutral at zero optical thickness" {
  let names = ["lead", "iron", "concrete", "water", "air", "unknown"]
  let mut i = 0
  while i < names.length() {
    assert_close(buildup_factor_taylor(1.0, 0.0, names[i]), 1.0, 1.0e-12)
    assert_true(buildup_factor_taylor(1.0, 1.0, names[i]) >= 0.0)
    i = i + 1
  }
  assert_close(buildup_multiplier(Material::lead(), 1.0, 0.0), 1.0, 1.0e-12)
}

///|
test "inverse square and dose units are consistent" {
  let near = inverse_square_fluence(100.0, 1.0)
  let far = inverse_square_fluence(100.0, 2.0)
  assert_close(near / far, 4.0, 1.0e-12)
  assert_close(inverse_square_scale(10.0, 1.0, 2.0), 2.5, 1.0e-12)
  let dose = dose_rate_from_deposition(1.0, 1.0, 1000.0)
  assert_close(dose, 3600.0 * mev_to_joule, 1.0e-22)
  assert_close(
    kerma_from_energy_fluence(1.0, 1.0),
    1000.0 * mev_to_joule,
    1.0e-22,
  )
}

///|
test "material response scans have valid point ordering" {
  let curve = scan_energy_response(
    [ShieldingLayer::new(Material::lead(), 1.0)],
    EnergyScanConfig::new(0.01, 10.0, 30, true),
  )
  let mut i = 1
  while i < curve.points.length() {
    assert_true(curve.points[i].energy > curve.points[i - 1].energy)
    assert_true(curve.points[i].transmission >= 0.0)
    assert_true(curve.points[i].transmission <= 1.0)
    i = i + 1
  }
  assert_true(
    curve.first_below(0.000001) is Some(_) || curve.first_below(1.0) is Some(_),
  )
}
