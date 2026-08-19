// Stable text reports for CLI, notebooks, and regression fixtures.

///|
fn report_number(value : Double) -> String {
  if value.is_nan() {
    "NaN"
  } else if value.is_inf() {
    "Inf"
  } else {
    value.to_string()
  }
}

///|
/// Serializes an energy response curve as CSV.
pub fn energy_curve_csv(curve : EnergyCurve) -> String {
  let lines = ["energy_mev,transmission,buildup_transmission,attenuation_db"]
  let mut i = 0
  while i < curve.points.length() {
    let point = curve.points[i]
    lines.push(
      report_number(point.energy) +
      "," +
      report_number(point.transmission) +
      "," +
      report_number(point.buildup_transmission) +
      "," +
      report_number(point.attenuation_db),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes per-layer dose estimates as CSV.
pub fn dose_report_csv(report : DoseReport) -> String {
  let lines = [
    "layer,material,deposited_mev_per_history,mass_g,dose_gy_per_history,dose_gy_per_hour",
  ]
  let mut i = 0
  while i < report.layers.length() {
    let layer = report.layers[i]
    lines.push(
      layer.layer_index.to_string() +
      "," +
      layer.material_name +
      "," +
      report_number(layer.deposited_energy_mev_per_history) +
      "," +
      report_number(layer.mass_grams) +
      "," +
      report_number(layer.dose_gy_per_history) +
      "," +
      report_number(layer.dose_rate_gy_per_hour),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Produces a concise transport summary for a terminal report.
pub fn transport_summary_text(result : TransportResult) -> String {
  let lines = [
    "histories=" + result.histories.to_string(),
    "transmitted=" + result.transmitted.to_string(),
    "absorbed=" + result.absorbed.to_string(),
    "backscattered=" + result.backscattered.to_string(),
    "cutoff=" + result.cutoff.to_string(),
    "transmission=" + report_number(result.transmission_fraction),
    "sem=" + report_number(result.transmission_sem),
    "mean_transmitted_energy_mev=" +
    report_number(result.mean_transmitted_energy),
    "mean_deposited_energy_mev=" + report_number(result.mean_deposited_energy),
  ]
  lines.join("\n")
}

///|
/// Produces a markdown table for layer interaction tallies.
pub fn interaction_tally_markdown(tallies : Array[InteractionTally]) -> String {
  let lines = [
    "| Layer | Photoelectric | Compton | Pair production | Virtual | Boundary |",
    "| ---: | ---: | ---: | ---: | ---: | ---: |",
  ]
  let mut i = 0
  while i < tallies.length() {
    let tally = tallies[i]
    lines.push(
      "| " +
      i.to_string() +
      " | " +
      tally.photoelectric.to_string() +
      " | " +
      tally.compton.to_string() +
      " | " +
      tally.pair_production.to_string() +
      " | " +
      tally.virtual_collisions.to_string() +
      " | " +
      tally.boundary_crossings.to_string() +
      " |",
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Produces a human-readable audit report.
pub fn audit_report_text(report : AuditReport) -> String {
  let lines = [
    "status=" + report.status(),
    "checked_layers=" + report.checked_layers.to_string(),
    "findings=" + report.findings.length().to_string(),
  ]
  let mut i = 0
  while i < report.findings.length() {
    let finding = report.findings[i]
    let severity = match finding.severity {
      AuditSeverity::Info => "info"
      AuditSeverity::Warning => "warning"
      AuditSeverity::Error => "error"
    }
    lines.push(
      severity +
      ":" +
      finding.code +
      ":layer=" +
      finding.layer_index.to_string() +
      ":" +
      finding.message,
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Produces a compact design search report.
pub fn design_result_text(result : DesignSearchResult) -> String {
  let lines = [
    "target_transmission=" + report_number(result.target_transmission),
    "candidates_evaluated=" + result.candidates_evaluated.to_string(),
    "feasible=" + result.feasible.to_string(),
  ]
  match result.best_design {
    Some(design) => {
      lines.push("total_thickness_cm=" + report_number(design.total_thickness))
      lines.push("optical_depth=" + report_number(design.optical_depth))
      lines.push("transmission=" + report_number(design.transmission))
      lines.push("layers=" + design.layers.length().to_string())
    }
    None => lines.push("best_design=none")
  }
  lines.join("\n")
}

///|
/// Produces a benchmark markdown table.
pub fn benchmark_markdown(report : BenchmarkReport) -> String {
  let lines = [
    "| Case | Histories | Elapsed ms | Histories/s | Transmission | SEM |", "| --- | ---: | ---: | ---: | ---: | ---: |",
  ]
  let mut i = 0
  while i < report.measurements.length() {
    let sample = report.measurements[i]
    lines.push(
      "| " +
      sample.name +
      " | " +
      sample.histories.to_string() +
      " | " +
      report_number(sample.elapsed_millis) +
      " | " +
      report_number(sample.histories_per_second) +
      " | " +
      report_number(sample.transmission_fraction) +
      " | " +
      report_number(sample.transmission_sem) +
      " |",
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Returns a one-line material cross-section summary.
pub fn material_summary(material : Material, energy : Double) -> String {
  let cross = material.cross_sections(energy)
  material.name +
  "@" +
  report_number(energy) +
  "MeV total=" +
  report_number(cross.total) +
  " photo=" +
  report_number(cross.photoelectric) +
  " compton=" +
  report_number(cross.compton) +
  " pair=" +
  report_number(cross.pair_production)
}

///|
/// Returns a stable one-line spectrum summary.
pub fn spectrum_summary(spectrum : EnergySpectrum) -> String {
  "lines=" +
  spectrum.length().to_string() +
  " mean_mev=" +
  report_number(spectrum.mean_energy()) +
  " variance=" +
  report_number(spectrum.variance()) +
  " min_mev=" +
  report_number(spectrum.minimum_energy()) +
  " max_mev=" +
  report_number(spectrum.maximum_energy())
}
