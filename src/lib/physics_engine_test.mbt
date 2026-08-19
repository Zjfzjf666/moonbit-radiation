// Physical equation and analytical workflow regression tests.

///|
test "Compton equations are inverse-consistent" {
  let energies = [0.05, 0.122, 0.511, 1.0, 5.0, 10.0]
  let angles = [-1.0, -0.5, 0.0, 0.5, 1.0]
  let mut i = 0
  while i < energies.length() {
    let mut j = 0
    while j < angles.length() {
      let scattered = compton_scattered_energy(energies[i], angles[j])
      let recovered = compton_cosine_from_energies(energies[i], scattered)
      assert_true(scattered > 0.0 && scattered <= energies[i])
      assert_close(recovered, angles[j], 1.0e-10)
      assert_close(
        compton_recoil_energy(energies[i], angles[j]) + scattered,
        energies[i],
        1.0e-10,
      )
      j = j + 1
    }
    i = i + 1
  }
}

///|
test "physical constants and thresholds" {
  assert_true(pair_production_allowed(1.022) || !pair_production_allowed(1.0))
  assert_close(photon_wavelength_nm(1.0), 1.239841984e-3, 1.0e-12)
  assert_close(energy_joule_to_mev(energy_mev_to_joule(2.5)), 2.5, 1.0e-12)
  assert_true(klein_nishina_weight(1.0, 1.0) > klein_nishina_weight(1.0, -1.0))
  assert_close(required_optical_depth(1.0), 0.0, 1.0e-12)
  assert_close(required_optical_depth(0.0), 0.0, 1.0e-12)
  assert_close(transmission_to_db(1.0), 0.0, 1.0e-12)
  assert_true(transmission_to_db(0.1) > 9.9)
}

///|
test "material cross sections and channel probabilities" {
  let materials = standard_materials()
  let energies = calibration_energies()
  let mut i = 0
  while i < materials.length() {
    let mut j = 0
    while j < energies.length() {
      let cross = materials[i].cross_sections(energies[j])
      assert_true(cross.total >= 0.0)
      assert_true(cross.photoelectric >= 0.0)
      assert_true(cross.compton >= 0.0)
      assert_true(cross.pair_production >= 0.0)
      assert_true(cross.probability(InteractionType::Photoelectric) >= 0.0)
      assert_true(cross.probability(InteractionType::Compton) >= 0.0)
      assert_true(cross.dominant() != InteractionType::Source)
      j = j + 1
    }
    let report = audit_material(materials[i])
    assert_true(report.passed)
    i = i + 1
  }
}

///|
test "analytical stack models agree at zero thickness" {
  let empty = LayerStack::from_layers([])
  assert_close(empty.analytic_transmission(1.0), 1.0, 1.0e-12)
  assert_close(empty.analytic_buildup_transmission(1.0), 1.0, 1.0e-12)
  let zero = [ShieldingLayer::new(Material::lead(), 0.0)]
  assert_close(
    LayerStack::from_layers(zero).analytic_transmission(1.0),
    1.0,
    1.0e-12,
  )
  assert_close(oblique_stack_transmission(zero, 1.0, 1.0), 1.0, 1.0e-12)
  assert_close(geometric_buildup(0.0, 10), 1.0, 1.0e-12)
}

///|
test "analytical scans are monotone in thickness" {
  let material = Material::lead()
  let energies = [0.1, 0.662, 1.25, 5.0]
  let mut i = 0
  while i < energies.length() {
    let first = material.get_total_mu(energies[i])
    assert_true(first >= 0.0)
    let t0 = @math.exp(-first * 0.0)
    let t1 = @math.exp(-first * 1.0)
    let t2 = @math.exp(-first * 2.0)
    assert_true(t0 >= t1 && t1 >= t2)
    i = i + 1
  }
  let curve = scan_energy_response(
    lead_concrete_wall(2.0, 5.0),
    EnergyScanConfig::new(0.05, 5.0, 12, true),
  )
  assert_true(curve.length() == 12)
  assert_true(curve.minimum_transmission <= curve.maximum_transmission)
  assert_true(curve.integral() >= 0.0)
}

///|
test "engineering design search finds and audits feasible candidates" {
  let lead = Material::lead()
  let result = search_single_material(lead, 0.662, 0.01, 20.0, 0.5)
  assert_true(result.candidates_evaluated > 0)
  assert_true(result.feasible)
  match result.best_design {
    Some(design) => {
      assert_true(design.transmission <= 0.01)
      assert_true(design.total_thickness <= 20.0)
      assert_true(design.optical_depth > 0.0)
    }
    None =>
      fail("lead should meet one percent transmission in twenty centimetres")
  }
  let pair = search_two_layer_grid(
    lead,
    Material::concrete(),
    0.662,
    0.05,
    5.0,
    20.0,
    1.0,
  )
  assert_true(pair.candidates_evaluated > 0)
  let metrics = compare_materials(standard_materials(), 1.25, 0.01)
  assert_true(metrics.length() == 5)
  assert_true(metrics[0].hvl > 0.0)
}

///|
test "spectrum weighted analytical responses are bounded" {
  let layers = lead_concrete_wall(1.0, 5.0)
  let cobalt = EnergySpectrum::cobalt_60()
  let narrow = spectrum_weighted_transmission(layers, cobalt)
  let buildup = spectrum_weighted_buildup(layers, cobalt)
  assert_true(narrow >= 0.0 && narrow <= 1.0)
  assert_true(buildup >= 0.0)
  assert_true(transmitted_energy_fluence(layers, cobalt, 100.0) >= 0.0)
  let interval = EnergyInterval::{ lower: 0.1, upper: 2.0 }
  assert_true(
    integrate_transmission_over_energy(Material::lead(), interval, 1.0, 20) >
    0.0,
  )
}
