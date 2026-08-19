// Maintenance metrics for long-lived production deployments.

///|
/// Computes a material table completeness ratio.
pub fn material_table_completeness(material : Material) -> Double {
  let expected = material.energy_grid.length().to_double() * 4.0
  let actual = (material.mass_atten_total.length() +
  material.mass_photoelectric.length() +
  material.mass_compton.length() +
  material.mass_pair_prod.length()).to_double()
  safe_ratio(actual, expected)
}

///|
/// Computes a stack density range.
pub fn stack_density_range(layers : Array[ShieldingLayer]) -> (Double, Double) {
  let values = layers.map(layer => layer.material.density)
  (array_minimum(values), array_maximum(values))
}

///|
/// Computes a stack thickness range.
pub fn stack_thickness_range(
  layers : Array[ShieldingLayer],
) -> (Double, Double) {
  let values = layers.map(layer => layer.thickness)
  (array_minimum(values), array_maximum(values))
}

///|
/// Returns a material maintenance score.
pub fn material_maintenance_score(material : Material) -> Double {
  if material_maintenance_gate(material).passed {
    material_table_completeness(material)
  } else {
    0.0
  }
}

///|
/// Returns a stack maintenance score.
pub fn stack_maintenance_score(layers : Array[ShieldingLayer]) -> Double {
  if stack_maintenance_gate(layers).passed {
    1.0 / (1.0 + layer_balance_index(layers))
  } else {
    0.0
  }
}

///|
/// Creates a maintenance score gate.
pub fn maintenance_score_gate(
  material : Material,
  layers : Array[ShieldingLayer],
  minimum_score : Double,
) -> QualityGate {
  let score = material_maintenance_score(material) *
    stack_maintenance_score(layers)
  make_quality_gate(
    "maintenance-score",
    score >= minimum_score,
    AuditSeverity::Warning,
    "score=" + score.to_string(),
  )
}

///|
/// Creates a long-lived maintenance report.
pub fn long_lived_maintenance_report(
  material : Material,
  layers : Array[ShieldingLayer],
  minimum_score : Double,
) -> QualityReport {
  let gates = [
    material_maintenance_gate(material),
    stack_maintenance_gate(layers),
    maintenance_score_gate(material, layers, minimum_score),
  ]
  let mut passed = true
  let mut errors = 0
  let mut warnings = 0
  let mut i = 0
  while i < gates.length() {
    passed = passed && gates[i].passed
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
/// Produces a compact maintenance metrics summary.
pub fn maintenance_metrics_summary(
  material : Material,
  layers : Array[ShieldingLayer],
) -> String {
  let (minimum_density, maximum_density) = stack_density_range(layers)
  let (minimum_thickness, maximum_thickness) = stack_thickness_range(layers)
  "material_score=" +
  material_maintenance_score(material).to_string() +
  ",stack_score=" +
  stack_maintenance_score(layers).to_string() +
  ",density_range=" +
  minimum_density.to_string() +
  ":" +
  maximum_density.to_string() +
  ",thickness_range=" +
  minimum_thickness.to_string() +
  ":" +
  maximum_thickness.to_string()
}
