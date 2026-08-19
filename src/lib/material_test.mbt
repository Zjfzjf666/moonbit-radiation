// Material table, mixture, and ranking tests.

///|
test "material tables expose stable ranges and checksums" {
  let materials = standard_materials()
  assert_true(materials.length() == 5)
  let mut i = 0
  while i < materials.length() {
    let material = materials[i]
    let range = material.energy_range()
    assert_true(range.lower > 0.0)
    assert_true(range.upper > range.lower)
    assert_true(material.table_checksum() > 0.0)
    assert_true(material.mass_attenuation(1.0) >= 0.0)
    assert_true(material.mass_channel(1.0, InteractionType::Compton) >= 0.0)
    i = i + 1
  }
}

///|
test "scaled and mixed materials are table-compatible" {
  let lead = Material::lead()
  let scaled = lead.scaled("Scaled Lead", 0.5)
  assert_true(scaled.name == "Scaled Lead")
  assert_close(scaled.get_total_mu(1.0), lead.get_total_mu(1.0) * 0.5, 1.0e-10)
  let mixture = mix_materials(
    [Material::lead(), Material::concrete()],
    [0.25, 0.75],
    "Shield Mix",
    4.0,
  )
  assert_true(mixture.name == "Shield Mix")
  assert_close(mixture.density, 4.0, 1.0e-12)
  assert_true(mixture.get_total_mu(1.0) > 0.0)
  assert_true(audit_material(mixture).passed)
}

///|
test "material ranking is descending by linear coefficient" {
  let ranked = rank_materials(standard_materials(), 0.662)
  assert_true(ranked.length() == 5)
  let mut i = 1
  while i < ranked.length() {
    assert_true(ranked[i - 1].1 >= ranked[i].1)
    i = i + 1
  }
  assert_true(ranked[0].0 == "Lead")
}

///|
test "custom mixtures reject negative fractions without negative tables" {
  let mixture = mix_materials(
    [Material::water(), Material::air()],
    [-1.0, 2.0],
    "Positive Mix",
    1.0,
  )
  let mut i = 0
  while i < mixture.mass_atten_total.length() {
    assert_true(mixture.mass_atten_total[i] >= 0.0)
    assert_true(mixture.mass_photoelectric[i] >= 0.0)
    assert_true(mixture.mass_compton[i] >= 0.0)
    assert_true(mixture.mass_pair_prod[i] >= 0.0)
    i = i + 1
  }
}

///|
test "material lookup is case insensitive and bounded" {
  assert_true(Material::find_by_name("LEAD") is Some(_))
  assert_true(Material::find_by_name("Pb") is Some(_))
  assert_true(Material::find_by_name("h2o") is Some(_))
  assert_true(Material::find_by_name("unknown") is None)
  let materials = standard_materials()
  let energies = [0.0001, 0.01, 0.2, 1.0, 10.0, 100.0]
  let mut i = 0
  while i < materials.length() {
    let mut j = 0
    while j < energies.length() {
      assert_true(materials[i].get_total_mu(energies[j]) >= 0.0)
      j = j + 1
    }
    i = i + 1
  }
}
