// Reproducibility and physical consistency audits.

///|
fn add_finding(
  findings : Array[AuditFinding],
  severity : AuditSeverity,
  code : String,
  message : String,
  layer_index : Int,
  value : Double,
) -> Unit {
  findings.push(AuditFinding::{ severity, code, message, layer_index, value })
}

///|
fn nonnegative_array(values : Array[Double]) -> Bool {
  let mut i = 0
  while i < values.length() {
    if values[i] < 0.0 || values[i].is_nan() {
      return false
    }
    i = i + 1
  }
  true
}

///|
/// Audits a material's density, grid, and cross-section tables.
pub fn audit_material(material : Material) -> AuditReport {
  let findings = []
  if material.density <= 0.0 || material.density.is_nan() {
    add_finding(
      findings,
      AuditSeverity::Error,
      "density",
      "material density must be positive",
      -1,
      material.density,
    )
  }
  if material.energy_grid.length() == 0 {
    add_finding(
      findings,
      AuditSeverity::Error,
      "energy-grid-empty",
      "material energy grid is empty",
      -1,
      0.0,
    )
  }
  let tables_match = material.energy_grid.length() ==
    material.mass_atten_total.length() &&
    material.energy_grid.length() == material.mass_photoelectric.length() &&
    material.energy_grid.length() == material.mass_compton.length() &&
    material.energy_grid.length() == material.mass_pair_prod.length()
  if !tables_match {
    add_finding(
      findings,
      AuditSeverity::Error,
      "table-length",
      "cross-section tables must match the energy grid length",
      -1,
      material.energy_grid.length().to_double(),
    )
  }
  let mut i = 1
  while i < material.energy_grid.length() {
    if material.energy_grid[i] <= material.energy_grid[i - 1] {
      add_finding(
        findings,
        AuditSeverity::Error,
        "energy-order",
        "energy grid must be strictly increasing",
        -1,
        material.energy_grid[i],
      )
      break
    }
    i = i + 1
  }
  if !nonnegative_array(material.mass_atten_total) ||
    !nonnegative_array(material.mass_photoelectric) ||
    !nonnegative_array(material.mass_compton) ||
    !nonnegative_array(material.mass_pair_prod) {
    add_finding(
      findings,
      AuditSeverity::Error,
      "negative-cross-section",
      "mass attenuation coefficients must be non-negative",
      -1,
      0.0,
    )
  }
  if findings.length() == 0 {
    add_finding(
      findings,
      AuditSeverity::Info,
      "material-ok",
      "material tables passed the consistency audit",
      -1,
      material.density,
    )
  }
  {
    passed: findings.all(finding => finding.severity != AuditSeverity::Error),
    findings,
    checked_layers: 0,
  }
}

///|
/// Audits every material and thickness in a stack.
pub fn audit_layers(layers : Array[ShieldingLayer]) -> AuditReport {
  let findings = []
  let mut i = 0
  while i < layers.length() {
    let material_report = audit_material(layers[i].material)
    let mut j = 0
    while j < material_report.findings.length() {
      let original = material_report.findings[j]
      add_finding(
        findings,
        original.severity,
        original.code,
        original.message,
        i,
        original.value,
      )
      j = j + 1
    }
    if layers[i].thickness < 0.0 {
      add_finding(
        findings,
        AuditSeverity::Error,
        "negative-thickness",
        "layer thickness must not be negative",
        i,
        layers[i].thickness,
      )
    }
    if layers[i].thickness == 0.0 {
      add_finding(
        findings,
        AuditSeverity::Warning,
        "zero-thickness",
        "zero-thickness layer is ignored by transport",
        i,
        0.0,
      )
    }
    i = i + 1
  }
  {
    passed: findings.length() == 0 ||
    findings.all(finding => finding.severity != AuditSeverity::Error),
    findings,
    checked_layers: layers.length(),
  }
}

///|
/// Audits probabilities, tallies, and deposition dimensions of a result.
pub fn audit_transport(result : TransportResult) -> AuditReport {
  let findings = []
  let total = result.transmitted +
    result.absorbed +
    result.backscattered +
    result.cutoff
  if total != result.histories {
    add_finding(
      findings,
      AuditSeverity::Error,
      "history-conservation",
      "terminal history counts do not equal requested histories",
      -1,
      total.to_double(),
    )
  }
  if result.transmission_fraction < 0.0 || result.transmission_fraction > 1.0 {
    add_finding(
      findings,
      AuditSeverity::Error,
      "probability-range",
      "transmission fraction is outside [0, 1]",
      -1,
      result.transmission_fraction,
    )
  }
  if result.energy_deposition.length() != result.interaction_tallies.length() {
    add_finding(
      findings,
      AuditSeverity::Error,
      "tally-dimension",
      "deposition and interaction tally arrays differ in length",
      -1,
      result.energy_deposition.length().to_double(),
    )
  }
  let mut i = 0
  while i < result.energy_deposition.length() {
    if result.energy_deposition[i] < 0.0 || result.energy_deposition[i].is_nan() {
      add_finding(
        findings,
        AuditSeverity::Error,
        "negative-deposition",
        "energy deposition must be non-negative",
        i,
        result.energy_deposition[i],
      )
    }
    i = i + 1
  }
  {
    passed: findings.length() == 0,
    findings,
    checked_layers: result.energy_deposition.length(),
  }
}

///|
/// Returns the number of findings at or above a severity.
pub fn AuditReport::count_severity(
  self : AuditReport,
  severity : AuditSeverity,
) -> Int {
  let mut count = 0
  let mut i = 0
  while i < self.findings.length() {
    let current = self.findings[i].severity
    let matches = match severity {
      AuditSeverity::Info => true
      AuditSeverity::Warning =>
        current == AuditSeverity::Warning || current == AuditSeverity::Error
      AuditSeverity::Error => current == AuditSeverity::Error
    }
    if matches {
      count = count + 1
    }
    i = i + 1
  }
  count
}

///|
/// Returns a short status string for logs and reports.
pub fn AuditReport::status(self : AuditReport) -> String {
  if self.passed {
    "PASS"
  } else {
    "FAIL"
  }
}
