// Spectrum, source, and sampling boundary tests.

///|
test "mono and line constructors" {
  let mono = EnergySpectrum::mono(0.662)
  assert_true(mono.length() == 1)
  assert_close(mono.mean_energy(), 0.662, 1.0e-12)
  assert_close(mono.variance(), 0.0, 1.0e-12)
  assert_close(mono.minimum_energy(), 0.662, 1.0e-12)
  assert_close(mono.maximum_energy(), 0.662, 1.0e-12)
  let empty = EnergySpectrum::empty()
  assert_true(empty.length() == 0)
  assert_close(empty.sample(PRNG::new(1L)), 0.0, 1.0e-12)
  assert_close(EnergyLine::new(-1.0, -2.0).energy, 0.0, 1.0e-12)
  assert_close(EnergyLine::new(-1.0, -2.0).probability, 0.0, 1.0e-12)
}

///|
test "discrete source normalization and sampling" {
  let spectrum = EnergySpectrum::from_lines([
    EnergyLine::new(0.5, 1.0),
    EnergyLine::new(1.0, 3.0),
  ])
  assert_close(spectrum.total_probability, 4.0, 1.0e-12)
  let normalized = spectrum.normalize()
  assert_close(normalized.total_probability, 1.0, 1.0e-12)
  assert_close(normalized.mean_energy(), 0.875, 1.0e-12)
  assert_true(normalized.line(0) is Some(_))
  let prng = PRNG::new(123L)
  let mut i = 0
  while i < 100 {
    let value = normalized.sample(prng)
    assert_true(value == 0.5 || value == 1.0)
    i = i + 1
  }
}

///|
test "standard spectra have physical energies" {
  let cobalt = EnergySpectrum::cobalt_60()
  let cesium = EnergySpectrum::cesium_137()
  assert_true(cobalt.length() == 2)
  assert_close(cobalt.mean_energy(), 1.25285, 1.0e-5)
  assert_close(cesium.mean_energy(), 0.661657, 1.0e-8)
  assert_true(cobalt.minimum_energy() > 1.0)
  assert_true(cesium.maximum_energy() < 1.0)
  assert_true(cobalt.variance() > 0.0)
}

///|
test "spectrum models preserve normalization" {
  let brems = bremsstrahlung_spectrum(2.0, 0.5, 20)
  assert_true(brems.length() == 20)
  assert_close(brems.total_probability, 1.0, 1.0e-12)
  assert_true(brems.minimum_energy() > 0.0)
  let filtered = filter_spectrum(brems, Material::lead(), 0.1)
  assert_close(filtered.total_probability, 1.0, 1.0e-12)
  let threshold = threshold_spectrum(filtered, 1.0)
  assert_true(threshold.minimum_energy() >= 1.0)
  let combined = combine_spectra(
    cobalt_60_pencil_source().spectrum,
    EnergySpectrum::cesium_137(),
    1.0,
    1.0,
  )
  assert_close(combined.total_probability, 1.0, 1.0e-12)
}

///|
test "spectrum cumulative and quantile boundaries" {
  let spectrum = EnergySpectrum::from_lines([
    EnergyLine::new(1.0, 1.0),
    EnergyLine::new(2.0, 2.0),
    EnergyLine::new(3.0, 1.0),
  ])
  assert_close(cumulative_spectrum_probability(spectrum, 0.0), 0.0, 1.0e-12)
  assert_close(cumulative_spectrum_probability(spectrum, 1.0), 0.25, 1.0e-12)
  assert_close(cumulative_spectrum_probability(spectrum, 2.0), 0.75, 1.0e-12)
  assert_close(cumulative_spectrum_probability(spectrum, 4.0), 1.0, 1.0e-12)
  assert_close(spectrum_quantile(spectrum, -1.0), 1.0, 1.0e-12)
  assert_close(spectrum_quantile(spectrum, 0.0), 1.0, 1.0e-12)
  assert_close(spectrum_quantile(spectrum, 0.5), 2.0, 1.0e-12)
  assert_close(spectrum_quantile(spectrum, 1.0), 3.0, 1.0e-12)
}

///|
test "source directions and positions are valid" {
  let pencil = SourceConfig::pencil(
    EnergySpectrum::mono(1.0),
    Vector3::new(1.0, 2.0, 3.0),
    Vector3::new(0.0, 0.0, 10.0),
  )
  let isotropic = SourceConfig::isotropic(
    EnergySpectrum::mono(1.0),
    Vector3::zero(),
  )
  let planar = SourceConfig::planar(
    EnergySpectrum::mono(1.0),
    Vector3::zero(),
    Vector3::new(0.0, 0.0, 1.0),
    2.0,
  )
  let cone = SourceConfig::cone(
    EnergySpectrum::mono(1.0),
    Vector3::zero(),
    Vector3::new(0.0, 0.0, 1.0),
    0.2,
  )
  let prng = PRNG::new(789L)
  let p0 = pencil.sample_particle(prng)
  assert_close(p0.position.x, 1.0, 1.0e-12)
  assert_close(p0.direction.length(), 1.0, 1.0e-12)
  let mut i = 0
  while i < 100 {
    let p1 = isotropic.sample_particle(prng)
    let p2 = planar.sample_particle(prng)
    let p3 = cone.sample_particle(prng)
    assert_close(p1.direction.length(), 1.0, 1.0e-10)
    assert_close(p2.direction.length(), 1.0, 1.0e-10)
    assert_close(p3.direction.length(), 1.0, 1.0e-10)
    assert_true(p2.position.x.abs() <= 2.0 && p2.position.y.abs() <= 2.0)
    assert_true(
      cosine_between(p3.direction, Vector3::new(0.0, 0.0, 1.0)) >=
      @math.cos(0.2) - 1.0e-10,
    )
    i = i + 1
  }
}

///|
test "sampling helpers respect bounds" {
  let prng = PRNG::new(991L)
  let mut i = 0
  while i < 200 {
    let direction = sample_isotropic_direction(prng)
    let disk = sample_disk(3.0, prng)
    let rectangle = sample_rectangle(2.0, 1.0, prng)
    assert_close(direction.length(), 1.0, 1.0e-10)
    assert_true(disk.x * disk.x + disk.y * disk.y <= 9.0 + 1.0e-10)
    assert_true(rectangle.x.abs() <= 2.0 && rectangle.y.abs() <= 1.0)
    let normal = sample_normal(prng, 0.0, 1.0)
    assert_true(!normal.is_nan())
    let exponential = sample_exponential(prng, 2.0)
    assert_true(exponential >= 0.0)
    i = i + 1
  }
  assert_true(
    sample_cone_direction(Vector3::new(0.0, 0.0, 1.0), 0.0, prng).z > 0.999999,
  )
  assert_close(stratified_sample(-1, 10, prng), 0.0, 1.0e-12)
  assert_close(van_der_corput(-1), 0.0, 1.0e-12)
  assert_true(van_der_corput(0) > 0.0 && van_der_corput(0) < 1.0)
}
