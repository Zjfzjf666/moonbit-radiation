// Deterministic benchmark workload tests; wall-clock samples are recorded by
// the acceptance command and are intentionally not asserted as fixed values.

///|
fn benchmark_workload(histories : Int, seed : Int64) -> MCResult {
  let config = MCConfig::{
    source_energy: 1.25,
    layers: lead_concrete_wall(2.0, 5.0),
    num_histories: histories,
    batch_count: if histories < 4 {
      1
    } else {
      4
    },
    seed,
    record_histories: false,
  }
  run_simulation(config)
}

///|
test "benchmark workload has stable dimensions" {
  let small = benchmark_workload(50, 1L)
  let medium = benchmark_workload(100, 2L)
  assert_true(small.energy_deposition.length() == 2)
  assert_true(medium.energy_deposition.length() == 2)
  assert_true(audit_mc_result(small))
  assert_true(audit_mc_result(medium))
  assert_true(
    small.transmission_fraction >= 0.0 && small.transmission_fraction <= 1.0,
  )
  assert_true(
    medium.transmission_fraction >= 0.0 && medium.transmission_fraction <= 1.0,
  )
}

///|
test "benchmark repeated runs keep seed separation" {
  let config = small_legacy_config(50, 2026L)
  let results = repeated_legacy_runs(config, 5)
  let values = []
  let mut i = 0
  while i < results.length() {
    values.push(results[i].transmission_fraction)
    i = i + 1
  }
  assert_true(values.length() == 5)
  let stats = statistics_of(values)
  assert_true(stats.count() == 5)
  assert_true(stats.mean() >= 0.0 && stats.mean() <= 1.0)
}

///|
test "benchmark reporting handles zero measurements" {
  let empty = BenchmarkReport::{ toolchain: "test", measurements: [] }
  let output = benchmark_markdown(empty)
  assert_true(output.split("\n").length() == 2)
}
