// Dose conversion and shielding-design regression tests.

///|
test "layer mass follows density and footprint" {
  let layer = ShieldingLayer::new(Material::lead(), 2.0)
  assert_close(layer_mass_grams(layer, 10.0), 226.8, 1.0e-10)
  assert_close(layer_mass_grams(layer, 0.0), 0.0, 1.0e-12)
  assert_close(layer_mass_grams(layer, -1.0), 0.0, 1.0e-12)
  assert_close(
    layer_mass_grams(ShieldingLayer::new(Material::lead(), 0.0), 10.0),
    0.0,
    1.0e-12,
  )
}

///|
test "dose report scales linearly with source rate" {
  let result = run_transport(demo_transport_options(20))
  let layers = lead_concrete_wall(1.0, 2.0)
  let low = make_dose_report(result, layers, 100.0, 100.0)
  let high = make_dose_report(result, layers, 200.0, 100.0)
  assert_true(high.total_dose_gy_per_hour >= low.total_dose_gy_per_hour)
  assert_close(
    high.total_dose_gy_per_hour,
    low.total_dose_gy_per_hour * 2.0,
    1.0e-20,
  )
  assert_true(dose_rate_from_deposition(1.0, -1.0, 1.0) == 0.0)
  assert_true(photon_dose_coefficient(Material::water(), 1.0) > 0.0)
}

///|
test "design reductions clamp percentages" {
  assert_close(reduction_to_transmission(-10.0), 1.0, 1.0e-12)
  assert_close(reduction_to_transmission(0.0), 1.0, 1.0e-12)
  assert_close(reduction_to_transmission(50.0), 0.5, 1.0e-12)
  assert_close(reduction_to_transmission(120.0), 0.0, 1.0e-12)
  let materials = compare_materials(standard_materials(), 0.662, 0.001)
  let mut i = 0
  while i < materials.length() {
    assert_true(materials[i].required_thickness >= 0.0)
    assert_true(materials[i].tvl >= materials[i].hvl)
    i = i + 1
  }
}

///|
test "areal density and layer reversal are predictable" {
  let layers = lead_concrete_wall(2.0, 5.0)
  let reversed = reverse_layers(layers)
  assert_true(reversed[0].material.name == "Concrete")
  assert_true(reversed[1].material.name == "Lead")
  assert_close(areal_density(layers), areal_density(reversed), 1.0e-12)
  let scaled = scale_layers(layers, 2.0)
  assert_close(LayerStack::from_layers(scaled).thickness(), 14.0, 1.0e-12)
  assert_close(areal_density(scaled), areal_density(layers) * 2.0, 1.0e-12)
}
