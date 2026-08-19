// Boundary tests for the production analysis modules.

///|
test "unit, window, and source boundaries remain physical" {
  assert_close(quantity_to_mev(physical_quantity(1000.0, "keV")), 1.0, 1.0e-12)
  let window = TimeWindow::new(5.0, -2.0)
  assert_close(window.start_seconds, -2.0, 1.0e-12)
  assert_close(window.duration(), 7.0, 1.0e-12)
  let scheme = decay_scheme_cesium_137()
  assert_true(decay_scheme_physical(scheme))
  assert_true(decay_scheme_intensity(scheme) > 0.0)
  assert_close(
    activity_at(100.0, scheme.half_life_seconds, 0.0),
    100.0,
    1.0e-12,
  )
  let pulses = regular_pulse_train(0.0, 2.0, 1.0, 10.0, 3, 77L)
  assert_true(pulse_schedule_nonoverlap(pulses))
  assert_close(total_pulse_histories(pulses), 30.0, 1.0e-12)
}

///|
test "geometry mesh and field operations handle boundaries" {
  let mesh = Mesh3D::new(Vector3::zero(), Vector3::new(1.0, 1.0, 1.0), 2, 2, 2)
  mesh.deposit(Vector3::new(0.0, 0.0, 0.0), 2.0)
  mesh.deposit(Vector3::new(1.0, 1.0, 1.0), 3.0)
  assert_close(mesh.total_score(), 5.0, 1.0e-12)
  let interpolated = mesh_interpolated_score(mesh, Vector3::new(0.5, 0.5, 0.5))
  assert_true(interpolated >= 0.0 && interpolated <= 3.0)
  assert_true(mesh_count_above(mesh, 1.0) == 2)
  assert_true(field_physical(mesh))
  let profile = sample_mesh_segment(
    mesh,
    Vector3::zero(),
    Vector3::new(1.0, 1.0, 1.0),
    5,
  )
  assert_true(profile.length() == 5)
  assert_true(mesh_volume_integral(mesh) >= 0.0)
}

///|
test "detector spectra and calibration remain bounded" {
  let detector = DetectorModel::germanium("boundary", 1.0, 10.0)
  let spectrum = BinnedSpectrum::new(0.0, 2.0, 10)
  spectrum.add(0.661657, 100.0)
  spectrum.add(1.1732, 50.0)
  spectrum.live_time_seconds = 10.0
  spectrum.real_time_seconds = 10.0
  assert_true(detector.valid())
  assert_true(spectrum_quality_gate(spectrum))
  assert_close(spectrum.total_counts(), 150.0, 1.0e-12)
  let window = EnergyWindow::new(0.0, 1.0, "cs")
  assert_true(roi_count_summary(spectrum, window).net_counts > 0.0)
  let calibration = fit_detector_energy_scale(
    [0.0, 1.0, 2.0],
    [0.0, 0.5, 1.0],
    [0.01, 0.01, 0.01],
  )
  assert_true(calibration.model.valid)
  assert_close(detector_channel_energy(calibration, 1.0), 0.5, 1.0e-10)
  let response = detector_response(detector, Material::water(), 0.661657, 100.0)
  assert_true(
    response.full_energy_efficiency >= 0.0 &&
    response.full_energy_efficiency <= 1.0,
  )
}

///|
test "job planning preserves history conservation" {
  let options = demo_transport_options(12)
  let job = TransportJob::new("boundary-job", options, 5, "test")
  assert_true(job.partitioned_histories() == 12)
  assert_true(
    balanced_batch_sizes(12, 5).fold(init=0, (total, value) => total + value) ==
    12,
  )
  assert_true(recommended_batch_count(12, 5) <= 12)
  let checkpoint = checkpoint_for_results(job, [])
  assert_true(remaining_histories(checkpoint, job) == 12)
  assert_true(job_progress(job, 0) == 0.0)
  assert_true(job_memory(job) > 0L)
}

///|
test "dose and quality gates reject invalid boundaries" {
  assert_close(physical_transmission(-1.0), 0.0, 1.0e-12)
  assert_close(physical_transmission(2.0), 1.0, 1.0e-12)
  assert_close(
    energy_fluence_to_dose(-1.0, Material::water(), 1.0),
    0.0,
    1.0e-12,
  )
  let limit = ProtectionLimit::new("test", 1.0, 0.8)
  assert_close(protection_warning_level(limit), 0.8, 1.0e-12)
  let validation = validate_cases([
    validation_case("exact", 1.0, 1.0, 1.0e-12, 1.0e-12),
  ])
  assert_true(validation.accepted)
  let gate = validation_quality_gate(validation)
  assert_true(gate.passed)
}

///|
test "source, regression, and reporting paths compose" {
  let scheme = decay_scheme_cobalt_60()
  let lines = threshold_source_lines(scheme.lines, 1.0)
  assert_true(lines.length() == 2)
  let points = material_response_curve(Material::lead(), 0.1, 2.0, 3)
  let model = fit_response_curve(points, false)
  assert_true(model.valid)
  let calibration = fit_attenuation_scale(
    Material::lead(),
    [0.1, 1.0],
    [Material::lead().get_total_mu(0.1), Material::lead().get_total_mu(1.0)],
    [],
  )
  assert_true(calibration.model.valid)
  assert_true(calibration_summary(calibration).length() > 0)
  assert_true(
    activity_samples_csv(
      decay_scheme_series(scheme, 1.0, TimeWindow::new(0.0, 1.0), 3),
    ).length() >
    0,
  )
}
