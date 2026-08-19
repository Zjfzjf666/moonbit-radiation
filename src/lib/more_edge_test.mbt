// Additional high-value boundary cases for acceptance regression.

///|
test "source shapes tolerate extreme parameters" {
  let source = SourceConfig::cone(
    EnergySpectrum::mono(1.0),
    Vector3::zero(),
    Vector3::zero(),
    -1.0,
  )
  assert_true(source.direction.length() == 1.0)
  match source.shape {
    BeamShape::Cone(half_angle=angle) => assert_true(angle == 0.0)
    _ => fail("cone source must retain cone shape")
  }
  let wide = SourceConfig::planar(
    EnergySpectrum::mono(1.0),
    Vector3::zero(),
    Vector3::zero(),
    -2.0,
  )
  let particle = wide.sample_particle(PRNG::new(11L))
  assert_true(particle.position.x == 0.0 && particle.position.y == 0.0)
}

///|
test "spectrum filtering extremes stay normalized or empty" {
  let source = EnergySpectrum::from_lines([
    EnergyLine::new(0.1, 1.0),
    EnergyLine::new(1.0, 2.0),
  ])
  let high = threshold_spectrum(source, 10.0)
  assert_true(high.length() == 0)
  let low = threshold_spectrum(source, -1.0)
  assert_close(low.total_probability, 1.0, 1.0e-12)
  let transparent = filter_spectrum(source, Material::air(), 0.0)
  assert_close(transparent.total_probability, 1.0, 1.0e-12)
  let response = transport_spectrum_analytically(source, [])
  assert_close(response.mean_energy(), source.mean_energy(), 1.0e-12)
}

///|
test "finite difference zero deltas are guarded" {
  assert_close(finite_difference(1.0, 0.0, 0.5, 0.7), 0.0, 1.0e-12)
  assert_close(relative_finite_difference(0.0, 1.0, 0.5, 0.7), 0.0, 1.0e-12)
  assert_close(relative_finite_difference(1.0, 1.0, 0.0, 1.0), 0.0, 1.0e-12)
  assert_true(histories_for_sem(0.5, 1.0) == 1)
  assert_true(histories_for_sem(0.5, 0.0) == 0)
}

///|
test "cylinders and apertures repair sign conventions" {
  let cylinder = CylinderGeometry::new(
    -2.0,
    -4.0,
    Vector3::zero(),
    Vector3::zero(),
  )
  assert_close(cylinder.radius, 2.0, 1.0e-12)
  assert_close(cylinder.length, 4.0, 1.0e-12)
  assert_close(cylinder.axis.length(), 1.0, 1.0e-12)
  let aperture = RectangularAperture::new(
    -1.0,
    -2.0,
    Vector3::zero(),
    Vector3::zero(),
  )
  assert_close(aperture.half_width, 1.0, 1.0e-12)
  assert_close(aperture.half_height, 2.0, 1.0e-12)
  assert_close(projected_footprint_area(aperture, -1.0), 8.0, 1.0e-12)
  assert_close(
    clipped_aperture_area(
      aperture,
      Vector3::new(-0.5, -0.5, 0.0),
      Vector3::new(0.5, 0.5, 1.0),
    ),
    1.0,
    1.0e-12,
  )
}

///|
test "result audit survives empty recorded histories" {
  let result = run_transport({
    ..demo_transport_options(2),
    record_histories: false,
    history_limit: 0,
  })
  assert_true(result.recorded_histories.length() == 0)
  assert_true(result.path_statistics().count() == 0)
  assert_true(result.history_deposition_statistics().count() == 0)
  assert_true(result.event_type_count(InteractionType::Source) == 0)
}
