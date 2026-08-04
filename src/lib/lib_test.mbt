// Public-facing unit tests for the radiation library

///|
fn assert_close(
  actual : Double,
  expected : Double,
  tolerance : Double,
) -> Unit raise {
  let diff = (actual - expected).abs()
  assert_true(diff <= tolerance)
}

///|
test "PRNG reproducibility and bounds" {
  let seed = 42L
  let prng1 = PRNG::new(seed)
  let prng2 = PRNG::new(seed)

  // Verify repeatability
  let mut i = 0
  while i < 100 {
    let r1 = prng1.next_double()
    let r2 = prng2.next_double()
    assert_true(r1 == r2)
    assert_true(r1 >= 0.0 && r1 < 1.0)
    i = i + 1
  }
}

///|
test "Material database checks" {
  let pb = Material::lead()
  assert_true(pb.density == 11.34)

  // Check total linear attenuation at 1.0 MeV (mass atten = 0.071, density = 11.34)
  // mu = 0.071 * 11.34 = 0.80514
  assert_close(pb.get_total_mu(1.0), 0.80514, 1.0e-5)

  // Case-insensitive lookup
  let found = Material::find_by_name("pb")
  let found_ok = match found {
    Some(_) => true
    None => false
  }
  assert_true(found_ok)
}

///|
test "Analytical physics models" {
  // exponential attenuation
  // I0 = 100.0, mu = 0.5, x = 2.0 => I = 100 * exp(-1) = 36.787944
  assert_close(exponential_attenuation(100.0, 0.5, 2.0), 36.787944117, 1.0e-6)

  // HVL: ln(2)/mu = 0.693147/0.5 = 1.386294
  assert_close(half_value_layer(0.5), 1.38629436, 1.0e-6)

  // TVL: ln(10)/mu = 2.302585/0.5 = 4.60517
  assert_close(tenth_value_layer(0.5), 4.60517018, 1.0e-6)
}

///|
test "Monte Carlo simple shielding simulation" {
  let lead = Material::lead()
  let shield = [ShieldingLayer::{ material: lead, thickness: 2.0 }]

  let config = MCConfig::{
    source_energy: 1.0,
    layers: shield,
    num_histories: 100,
    batch_count: 5,
    seed: 987654321L,
    record_histories: false,
  }

  let result = run_simulation(config)

  // Check bounds
  assert_true(
    result.transmission_fraction >= 0.0 && result.transmission_fraction <= 1.0,
  )
  assert_true(
    result.absorbed_fraction >= 0.0 && result.absorbed_fraction <= 1.0,
  )
  assert_true(
    result.backscatter_fraction >= 0.0 && result.backscatter_fraction <= 1.0,
  )

  // Transmitted energy should be less than source energy (1.0 MeV)
  if result.transmission_fraction > 0.0 {
    assert_true(result.mean_transmitted_energy < 1.0)
  }

  // Total conservation check: transmitted + absorbed + backscattered should equal 1.0
  let total_frac = result.transmission_fraction +
    result.absorbed_fraction +
    result.backscatter_fraction
  assert_close(total_frac, 1.0, 1.0e-7)
}
