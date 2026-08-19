// Public API surface smoke tests across all package subsystems.

///|
test "compatibility conversion preserves primary fields" {
  let legacy = run_simulation(small_legacy_config(20, 77L))
  let converted = legacy_to_transport_result(legacy, 20)
  assert_true(converted.histories == 20)
  assert_close(
    converted.transmission_fraction,
    legacy.transmission_fraction,
    1.0e-12,
  )
  assert_close(
    converted.mean_transmitted_energy,
    legacy.mean_transmitted_energy,
    1.0e-12,
  )
  assert_true(
    converted.energy_deposition.length() == legacy.energy_deposition.length(),
  )
}

///|
test "model functions expose expected limits" {
  let material = Material::lead()
  assert_close(transmission_from_hvls(0.0), 1.0, 1.0e-12)
  assert_close(hvls_from_transmission(1.0), 0.0, 1.0e-12)
  assert_close(
    single_layer_buildup_transmission(material, 1.0, 0.0),
    1.0,
    1.0e-12,
  )
  assert_close(buildup_multiplier(material, 1.0, 0.0), 1.0, 1.0e-12)
  assert_true(
    integrate_transmission_over_energy(
      material,
      EnergyInterval::{ lower: 1.0, upper: 2.0 },
      1.0,
      2,
    ) >
    0.0,
  )
  assert_true(
    areal_attenuation_coefficient(lead_concrete_wall(1.0, 1.0), 1.0) > 0.0,
  )
}

///|
test "source helpers expose mean and maximum energy" {
  let cobalt = cobalt_60_pencil_source()
  assert_close(
    source_mean_energy(cobalt),
    cobalt.spectrum.mean_energy(),
    1.0e-12,
  )
  assert_close(source_maximum_energy(cobalt), 1.3325, 1.0e-12)
  let source = cesium_137_point_source()
  assert_close(source_mean_energy(source), 0.661657, 1.0e-8)
}

///|
test "response curves interpolate continuously" {
  let curve = scan_energy_response(
    [ShieldingLayer::new(Material::lead(), 1.0)],
    EnergyScanConfig::new(0.1, 1.0, 3, false),
  )
  let left = interpolate_curve(curve, 0.1)
  let middle = interpolate_curve(curve, 0.55)
  let right = interpolate_curve(curve, 1.0)
  assert_close(left, curve.points[0].transmission, 1.0e-12)
  assert_close(right, curve.points[2].transmission, 1.0e-12)
  assert_true(middle >= 0.0 && middle <= 1.0)
}
