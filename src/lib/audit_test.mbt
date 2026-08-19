// Physical audit and reporting tests.

///|
test "built-in material audit reports pass" {
  let materials = standard_materials()
  let mut i = 0
  while i < materials.length() {
    let report = audit_material(materials[i])
    assert_true(report.passed)
    assert_true(report.checked_layers == 0)
    assert_true(report.count_severity(AuditSeverity::Info) >= 1)
    assert_true(report.status() == "PASS")
    assert_true(audit_report_text(report).contains("material-ok"))
    i = i + 1
  }
}

///|
test "stack audit distinguishes warnings from errors" {
  let stack = [
    ShieldingLayer::new(Material::lead(), 0.0),
    ShieldingLayer::new(Material::concrete(), 1.0),
  ]
  let report = audit_layers(stack)
  assert_true(report.passed)
  assert_true(report.checked_layers == 2)
  assert_true(report.count_severity(AuditSeverity::Warning) >= 1)
  let invalid = [
    ShieldingLayer::{ material: Material::lead(), thickness: -1.0 },
  ]
  let invalid_report = audit_layers(invalid)
  assert_true(!invalid_report.passed)
  assert_true(invalid_report.count_severity(AuditSeverity::Error) >= 1)
  assert_true(invalid_report.status() == "FAIL")
}

///|
test "transport audit catches dimension and conservation errors" {
  let valid = run_transport(demo_transport_options(30))
  assert_true(audit_transport(valid).passed)
  let malformed = TransportResult::{
    histories: 3,
    transmitted: 1,
    absorbed: 1,
    backscattered: 0,
    cutoff: 0,
    transmission_fraction: 0.333,
    transmission_sem: 0.0,
    mean_transmitted_energy: 0.2,
    mean_deposited_energy: -1.0,
    energy_deposition: [-1.0],
    interaction_tallies: [],
    recorded_histories: [],
  }
  let report = audit_transport(malformed)
  assert_true(!report.passed)
  assert_true(report.count_severity(AuditSeverity::Error) >= 2)
  assert_true(audit_report_text(report).contains("negative-deposition"))
}

///|
test "report serializers include stable headers" {
  let curve = scan_energy_response(
    lead_concrete_wall(1.0, 1.0),
    EnergyScanConfig::new(0.1, 1.0, 4, false),
  )
  let csv = energy_curve_csv(curve)
  assert_true(csv.contains("energy_mev"))
  assert_true(csv.split("\n").length() == 5)
  let result = run_transport(demo_transport_options(20))
  let summary = transport_summary_text(result)
  assert_true(summary.contains("histories="))
  assert_true(
    interaction_tally_markdown(result.interaction_tallies).contains("Compton"),
  )
  let dose = make_dose_report(
    result,
    lead_concrete_wall(1.0, 1.0),
    100.0,
    100.0,
  )
  assert_true(dose_report_csv(dose).contains("dose_gy_per_hour"))
}
