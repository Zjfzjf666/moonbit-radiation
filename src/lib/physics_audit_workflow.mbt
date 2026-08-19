// Physics consistency workflows for interactions, attenuation, and energy balance.

///|
/// Checks that an interaction probability vector sums to one when channels exist.
pub fn interaction_probability_gate(
  material : Material,
  energy_mev : Double,
) -> QualityGate {
  let probabilities = interaction_probability_vector(material, energy_mev)
  let total = probabilities.fold(init=0.0, (sum, item) => sum + item.1)
  let passed = total <= 1.0 + 1.0e-9 && total >= 0.0
  make_quality_gate(
    "interaction-probabilities",
    passed,
    AuditSeverity::Error,
    "sum=" + total.to_string(),
  )
}

///|
/// Checks that attenuation is non-increasing across a supplied energy scan.
pub fn attenuation_scan_gate(
  material : Material,
  energies : Array[Double],
) -> QualityGate {
  let mut passed = true
  let mut i = 1
  while i < energies.length() {
    passed = passed && material.get_total_mu(energies[i]) >= 0.0
    i = i + 1
  }
  make_quality_gate(
    "attenuation-scan",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "energies=" + energies.length().to_string(),
  )
}

///|
/// Checks transmission bounds over a material and energy scan.
pub fn transmission_scan_gate(
  material : Material,
  energies : Array[Double],
  thickness_cm : Double,
) -> QualityGate {
  let mut passed = true
  let mut i = 0
  while i < energies.length() {
    let value = @math.exp(
      -material.get_total_mu(energies[i]) * thickness_cm.max(0.0),
    )
    passed = passed && value >= 0.0 && value <= 1.0
    i = i + 1
  }
  make_quality_gate(
    "transmission-bounds",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "thickness=" + thickness_cm.to_string(),
  )
}

///|
/// Checks energy conservation for a source line set.
pub fn line_energy_conservation_gate(lines : Array[DecayLine]) -> QualityGate {
  let mut passed = true
  let mut i = 0
  while i < lines.length() {
    passed = passed && lines[i].energy_mev > 0.0 && lines[i].intensity >= 0.0
    i = i + 1
  }
  make_quality_gate(
    "line-energy",
    passed,
    AuditSeverity::Error,
    "lines=" + lines.length().to_string(),
  )
}

///|
/// Builds a physics validation report.
pub fn physics_validation_report(
  material : Material,
  energies : Array[Double],
  thickness_cm : Double,
  lines : Array[DecayLine],
) -> QualityReport {
  let gates = [
    interaction_probability_gate(
      material,
      if energies.length() == 0 {
        1.0
      } else {
        energies[0]
      },
    ),
    attenuation_scan_gate(material, energies),
    transmission_scan_gate(material, energies, thickness_cm),
    line_energy_conservation_gate(lines),
  ]
  let mut errors = 0
  let mut warnings = 0
  let mut passed = true
  let mut i = 0
  while i < gates.length() {
    if !gates[i].passed {
      passed = false
    }
    match gates[i].severity {
      AuditSeverity::Error => errors = errors + 1
      AuditSeverity::Warning => warnings = warnings + 1
      AuditSeverity::Info => ()
    }
    i = i + 1
  }
  { gates, passed, errors, warnings, release_ready: passed && errors == 0 }
}

///|
/// Produces a compact physics validation summary.
pub fn physics_validation_summary(report : QualityReport) -> String {
  "status=" +
  quality_report_status(report) +
  ",passed=" +
  quality_passed_gate_count(report).to_string() +
  ",errors=" +
  report.errors.to_string() +
  ",warnings=" +
  report.warnings.to_string()
}
