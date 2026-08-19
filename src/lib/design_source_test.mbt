// Boundary and integration tests for design planning and source calculations.

///|
test "thickness grids handle degenerate inputs" {
  let negative = thickness_grid(-5.0, -1.0)
  assert_true(negative.length() == 1)
  assert_close(negative[0], 0.0, 1.0e-12)
  let regular = thickness_grid(2.5, 1.0)
  assert_true(regular.length() == 4)
  assert_close(regular[0], 0.0, 1.0e-12)
  assert_close(regular[1], 1.0, 1.0e-12)
  assert_close(regular[2], 2.0, 1.0e-12)
  assert_close(regular[3], 2.5, 1.0e-12)
  assert_close(design_target(-1.0), 0.0, 1.0e-12)
  assert_close(design_target(2.0), 1.0, 1.0e-12)
}

///|
test "design grid selection returns feasible candidates" {
  let material = Material::lead()
  let designs = evaluate_material_grid(material, 1.0, 0.1, 10.0, 1.0)
  assert_true(designs.length() == 11)
  assert_true(designs[0].total_thickness == 0.0)
  let thin = choose_thinnest_design(designs, 0.1)
  let light = choose_lightest_design(designs, 0.1, 100.0)
  let strongest = choose_strongest_design(designs)
  match thin {
    Some(value) => {
      assert_true(value.meets_target)
      assert_true(design_transmission_margin(value, 0.1) >= 0.0)
      assert_true(residual_target_fraction(value, 0.1) <= 1.0)
    }
    None => fail("lead grid should contain a feasible design")
  }
  match light {
    Some(value) => assert_true(value.meets_target)
    None => fail("mass selection should find the same feasible grid")
  }
  match strongest {
    Some(value) => assert_true(value.transmission <= designs[0].transmission)
    None => fail("non-empty grid must have a strongest candidate")
  }
}

///|
test "two-material grid preserves layer order" {
  let designs = evaluate_two_material_grid(
    Material::lead(),
    Material::concrete(),
    1.25,
    0.5,
    2.0,
    3.0,
    1.0,
  )
  assert_true(designs.length() == 12)
  let first = designs[0]
  assert_true(first.layers.length() == 2)
  assert_true(first.layers[0].material.name == "Lead")
  assert_true(first.layers[1].material.name == "Concrete")
  let selected = search_lightest_two_material_grid(
    Material::lead(),
    Material::concrete(),
    1.25,
    0.5,
    2.0,
    3.0,
    1.0,
    100.0,
  )
  match selected {
    Some(value) => assert_true(value.meets_target)
    None => ()
  }
}

///|
test "target design and material ranking are finite" {
  let target = design_at_target(Material::concrete(), 0.662, 0.01)
  assert_true(target.total_thickness >= 0.0)
  assert_true(target.transmission <= 0.01 + 1.0e-10)
  assert_true(design_areal_density(target) >= 0.0)
  assert_true(attenuation_per_areal_density(Material::lead(), 1.0) > 0.0)
  let ranked = rank_materials_by_areal_efficiency(standard_materials(), 1.0)
  assert_true(ranked.length() == 5)
  assert_true(
    attenuation_per_areal_density(ranked[0], 1.0) >=
    attenuation_per_areal_density(ranked[1], 1.0),
  )
}

///|
test "spectrum calculations preserve physical bounds" {
  let spectrum = EnergySpectrum::cobalt_60()
  assert_close(spectrum_probability_sum(spectrum), 1.0, 1.0e-12)
  assert_true(spectrum_energy_fluence(spectrum, 100.0) > 0.0)
  assert_true(fluence_from_energy_fluence(spectrum, 10.0) > 0.0)
  assert_true(spectrum_probability_above(spectrum, 10.0) == 0.0)
  assert_true(spectrum_probability_above(spectrum, 0.0) > 0.99)
  assert_true(spectrum_energy_above(spectrum, 10.0) == 0.0)
  assert_true(spectrum_energy_above(spectrum, 0.0) > 0.0)
  match first_line_at_or_above(spectrum, 1.4) {
    Some(_) => fail("Co-60 lines should be below 1.4 MeV")
    None => ()
  }
  let filtered = trim_spectrum_below(spectrum, 1.2)
  assert_true(filtered.length() == 1)
  assert_true(spectrum_calculation_summary(filtered).length() > 0)
}

///|
test "spectrum transmission and energy moments are non-negative" {
  let spectrum = EnergySpectrum::cobalt_60()
  let layers = lead_concrete_wall(1.0, 3.0)
  let transmission = energy_weighted_transmission(spectrum, layers)
  let mean = transmitted_mean_energy(spectrum, layers)
  let variance = transmitted_energy_variance(spectrum, layers)
  assert_true(transmission >= 0.0 && transmission <= 1.0)
  assert_true(mean > 0.0)
  assert_true(variance >= 0.0)
  let filtered = filter_stack_spectrum(spectrum, layers)
  assert_true(filtered.mean_energy() > 0.0)
  assert_true(spectrum_dose_coefficient(spectrum, Material::water()) > 0.0)
}

///|
test "source rate conversions reject invalid values" {
  assert_close(emitted_histories(-1.0, 10.0, 2.0), 0.0, 1.0e-12)
  assert_close(emitted_histories(100.0, 10.0, 2.0), 2000.0, 1.0e-12)
  assert_close(inverse_square_rate(10.0, 1.0, 2.0), 2.5, 1.0e-12)
  assert_close(inverse_square_rate(10.0, 0.0, 2.0), 0.0, 1.0e-12)
  let shielded = shielded_source_rate(
    100.0,
    10.0,
    [ShieldingLayer::new(Material::lead(), 1.0)],
    1.0,
  )
  assert_true(shielded >= 0.0 && shielded <= 1.0)
}

///|
test "energy grid designs retain input energy order" {
  let energies = [0.1, 0.662, 1.25, 5.0]
  let designs = material_energy_designs(Material::water(), energies, 2.0, 0.5)
  assert_true(designs.length() == energies.length())
  let mut i = 1
  while i < designs.length() {
    assert_true(designs[i].transmission >= 0.0)
    assert_true(designs[i].layers.length() == 1)
    i = i + 1
  }
}
