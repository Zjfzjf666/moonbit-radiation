// CSV and Markdown serializers for production workflow artifacts.

///|
/// Serializes a detector spectrum as CSV.
pub fn detector_spectrum_csv(spectrum : BinnedSpectrum) -> String {
  let lines = ["lower_mev,upper_mev,counts,weighted_energy_mev"]
  let mut i = 0
  while i < spectrum.bins.length() {
    let bin = spectrum.bins[i]
    lines.push(
      report_number(bin.lower_mev) +
      "," +
      report_number(bin.upper_mev) +
      "," +
      report_number(bin.counts) +
      "," +
      report_number(bin.weighted_energy),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes a time-dose series as CSV.
pub fn time_dose_series_csv(series : TimeDoseSeries) -> String {
  let lines = ["time_seconds,value,uncertainty"]
  let mut i = 0
  while i < series.points.length() {
    let point = series.points[i]
    lines.push(
      report_number(point.time_seconds) +
      "," +
      report_number(point.value) +
      "," +
      report_number(point.uncertainty),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes a mesh depth profile as CSV.
pub fn depth_profile_csv(profile : Array[(Double, Double)]) -> String {
  let lines = ["depth_cm,value"]
  let mut i = 0
  while i < profile.length() {
    lines.push(report_number(profile[i].0) + "," + report_number(profile[i].1))
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes job partitions for reproducibility manifests.
pub fn job_partitions_csv(job : TransportJob) -> String {
  let lines = ["partition,total_partitions,histories,seed,first_history_id"]
  let mut i = 0
  while i < job.partitions.length() {
    let partition = job.partitions[i]
    lines.push(
      partition.index.to_string() +
      "," +
      partition.total_partitions.to_string() +
      "," +
      partition.histories.to_string() +
      "," +
      partition.seed.to_string() +
      "," +
      partition.first_history_id.to_string(),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes activity samples as CSV.
pub fn activity_samples_csv(samples : Array[ActivitySample]) -> String {
  let lines = ["time_seconds,activity_bq,emitted_rate_per_second"]
  let mut i = 0
  while i < samples.length() {
    let sample = samples[i]
    lines.push(
      report_number(sample.time_seconds) +
      "," +
      report_number(sample.activity_bq) +
      "," +
      report_number(sample.emitted_rate),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes calibration residuals as CSV.
pub fn calibration_csv(result : CalibrationResult) -> String {
  let lines = ["index,residual"]
  let mut i = 0
  while i < result.residuals.length() {
    lines.push(i.to_string() + "," + report_number(result.residuals[i]))
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Renders a validation report as a Markdown table.
pub fn validation_markdown(report : ValidationReport) -> String {
  let lines = [
    "| Case | Expected | Observed | Absolute tolerance | Relative tolerance | Result |",
    "| --- | ---: | ---: | ---: | ---: | :---: |",
  ]
  let mut i = 0
  while i < report.cases.length() {
    let case = report.cases[i]
    lines.push(
      "| " +
      case.name +
      " | " +
      report_number(case.expected) +
      " | " +
      report_number(case.observed) +
      " | " +
      report_number(case.absolute_tolerance) +
      " | " +
      report_number(case.relative_tolerance) +
      " | " +
      validation_case_passes(case).to_string() +
      " |",
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Renders optimization candidates ordered by their objective score.
pub fn optimization_markdown(report : OptimizationReport) -> String {
  let sorted = sort_candidates_by_score(report.candidates)
  let lines = [
    "| Rank | Thickness cm | Mass g | Cost index | Dose rate | Score | Feasible |",
    "| ---: | ---: | ---: | ---: | ---: | ---: | :---: |",
  ]
  let mut i = 0
  while i < sorted.length() {
    let candidate = sorted[i]
    lines.push(
      "| " +
      (i + 1).to_string() +
      " | " +
      report_number(candidate.design.total_thickness) +
      " | " +
      report_number(candidate.mass_grams) +
      " | " +
      report_number(candidate.cost_index) +
      " | " +
      report_number(candidate.dose_rate) +
      " | " +
      report_number(candidate.score) +
      " | " +
      candidate.feasible.to_string() +
      " |",
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Renders a quality report as one stable Markdown section.
pub fn quality_markdown(report : QualityReport) -> String {
  let lines = [
    "## Quality gates",
    "",
    "status: **" + quality_report_status(report) + "**",
    "",
    "| Gate | Passed | Severity | Message |",
    "| --- | :---: | --- | --- |",
  ]
  let mut i = 0
  while i < report.gates.length() {
    let gate = report.gates[i]
    let severity = match gate.severity {
      AuditSeverity::Info => "info"
      AuditSeverity::Warning => "warning"
      AuditSeverity::Error => "error"
    }
    lines.push(
      "| " +
      gate.name +
      " | " +
      gate.passed.to_string() +
      " | " +
      severity +
      " | " +
      gate.message +
      " |",
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Renders a source scheme for a human-readable design record.
pub fn decay_scheme_markdown(scheme : DecayScheme) -> String {
  let lines = [
    "| Nuclide | Half-life s | Energy MeV | Intensity | Label |", "| --- | ---: | ---: | ---: | --- |",
  ]
  let mut i = 0
  while i < scheme.lines.length() {
    let line = scheme.lines[i]
    lines.push(
      "| " +
      scheme.nuclide +
      " | " +
      report_number(scheme.half_life_seconds) +
      " | " +
      report_number(line.energy_mev) +
      " | " +
      report_number(line.intensity) +
      " | " +
      line.label +
      " |",
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Renders an exposure report with protection status.
pub fn exposure_report_markdown(report : ExposureReport) -> String {
  let lines = [
    "| Scenario | Unshielded Gy | Shielded Gy | Reduction | Annualized Gy | Limit Gy | Within limit |",
    "| --- | ---: | ---: | ---: | ---: | ---: | :---: |",
    "| " +
    report.scenario_name +
    " | " +
    report_number(report.unshielded_dose_gy) +
    " | " +
    report_number(report.shielded_dose_gy) +
    " | " +
    report_number(report.reduction_fraction) +
    " | " +
    report_number(report.annualized_dose_gy) +
    " | " +
    report_number(report.limit.annual_limit_gy) +
    " | " +
    report.within_limit.to_string() +
    " |",
  ]
  lines.join("\n")
}

///|
/// Produces a complete artifact bundle summary for CI logs.
pub fn artifact_bundle_summary(
  job : TransportJob,
  report : QualityReport,
  spectrum : BinnedSpectrum,
) -> String {
  "job=" +
  job.name +
  "\npartitions=" +
  job.partitions.length().to_string() +
  "\nhistories=" +
  job.requested_histories.to_string() +
  "\nquality=" +
  quality_report_status(report) +
  "\nbins=" +
  spectrum.bins.length().to_string() +
  "\ntotal_counts=" +
  report_number(spectrum.total_counts())
}
