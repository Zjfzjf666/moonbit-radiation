// PRNG, low-discrepancy, and interaction-channel boundary tests.

///|
test "prng seed edge cases remain reproducible" {
  let zero_a = PRNG::new(0L)
  let zero_b = PRNG::new(0L)
  let bounds = PRNG::new(0L)
  let negative_a = PRNG::new(-7L)
  let negative_b = PRNG::new(-7L)
  let mut i = 0
  while i < 300 {
    assert_true(zero_a.next_int64() == zero_b.next_int64())
    assert_true(negative_a.next_int64() == negative_b.next_int64())
    let value = bounds.next_double()
    assert_true(value >= 0.0 && value < 1.0)
    i = i + 1
  }
}

///|
test "low discrepancy sequence is deterministic and bounded" {
  let first = low_discrepancy_energies(0.1, 10.0, 64)
  let second = low_discrepancy_energies(0.1, 10.0, 64)
  assert_true(first.length() == 64)
  assert_true(first.length() == second.length())
  let mut i = 0
  while i < first.length() {
    assert_true(first[i] >= 0.1 && first[i] <= 10.0)
    assert_true(first[i] == second[i])
    i = i + 1
  }
  assert_true(low_discrepancy_energies(1.0, 2.0, 0).length() == 0)
}

///|
test "interaction sampling only emits modelled channels" {
  let materials = standard_materials()
  let energies = [0.05, 0.5, 1.25, 5.0]
  let prng = PRNG::new(1234L)
  let mut i = 0
  while i < materials.length() {
    let mut j = 0
    while j < energies.length() {
      let mut k = 0
      while k < 25 {
        let interaction = sample_interaction(materials[i], energies[j], prng)
        assert_true(
          interaction == InteractionType::Photoelectric ||
          interaction == InteractionType::Compton ||
          interaction == InteractionType::PairProduction,
        )
        k = k + 1
      }
      j = j + 1
    }
    i = i + 1
  }
}

///|
test "normal and exponential samplers handle degenerate scales" {
  let prng = PRNG::new(55L)
  let mut i = 0
  while i < 100 {
    assert_close(sample_normal(prng, 3.0, 0.0), 3.0, 1.0e-12)
    let normal = sample_normal(prng, 0.0, -1.0)
    assert_true(!normal.is_nan() && !normal.is_inf())
    assert_close(sample_exponential(prng, 0.0), 0.0, 1.0e-12)
    assert_close(sample_exponential(prng, -1.0), 0.0, 1.0e-12)
    i = i + 1
  }
}

///|
test "cone sampling tracks the requested axis" {
  let prng = PRNG::new(888L)
  let axis = Vector3::new(1.0, 1.0, 1.0).normalize()
  let mut i = 0
  while i < 100 {
    let direction = sample_cone_direction(axis, 0.25, prng)
    assert_close(direction.length(), 1.0, 1.0e-10)
    assert_true(cosine_between(axis, direction) >= @math.cos(0.25) - 1.0e-9)
    i = i + 1
  }
}
