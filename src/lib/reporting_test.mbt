// Text report and benchmark-schema tests.

///|
test "report text is deterministic for equal inputs" {
  let layers = lead_concrete_wall(1.0, 2.0)
  let first = assess_shielding(layers, 0.662)
  let second = assess_shielding(layers, 0.662)
  assert_close(first.narrow_transmission, second.narrow_transmission, 1.0e-12)
  let design = search_single_material(Material::lead(), 0.662, 0.1, 10.0, 0.25)
  let text = design_result_text(design)
  assert_true(text.contains("target_transmission"))
  assert_true(text.contains("candidates_evaluated"))
  let spectrum_text = spectrum_summary(EnergySpectrum::cobalt_60())
  assert_true(spectrum_text.contains("mean_mev"))
  let material_text = material_summary(Material::lead(), 1.0)
  assert_true(material_text.contains("Lead@"))
}

///|
test "csv and markdown reports preserve row counts" {
  let curve = scan_energy_response(
    lead_concrete_wall(1.0, 1.0),
    EnergyScanConfig::new(0.1, 1.0, 5, false),
  )
  let csv_lines = energy_curve_csv(curve).split("\n")
  assert_true(csv_lines.length() == 6)
  let result = run_transport(demo_transport_options(25))
  let markdown = interaction_tally_markdown(result.interaction_tallies).split(
    "\n",
  )
  assert_true(markdown.length() == result.interaction_tallies.length() + 2)
  let dose = make_dose_report(
    result,
    lead_concrete_wall(1.0, 1.0),
    1000.0,
    10.0,
  )
  assert_true(dose.layers.length() == 2)
  assert_true(dose.total_dose_gy_per_hour >= 0.0)
}

///|
test "benchmark schema accepts measured-looking samples" {
  let report = BenchmarkReport::{
    toolchain: "moon 0.1.20260807",
    measurements: [
      BenchmarkMeasurement::{
        name: "native-small",
        histories: 1000,
        elapsed_millis: 12.5,
        histories_per_second: 80000.0,
        transmission_fraction: 0.1,
        transmission_sem: 0.01,
      },
    ],
  }
  let markdown = benchmark_markdown(report)
  assert_true(markdown.contains("native-small"))
  assert_true(markdown.contains("Histories/s"))
}
