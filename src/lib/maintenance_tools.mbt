// Maintenance helpers for schema checks, compatibility, and stable upgrades.

///|
/// Checks that a material's channels stay non-negative at all tabulated energies.
pub fn material_channels_nonnegative(material : Material) -> Bool {
  let channels = [
    material.mass_atten_total,
    material.mass_photoelectric,
    material.mass_compton,
    material.mass_pair_prod,
  ]
  let mut valid = true
  let mut i = 0
  while i < channels.length() {
    let mut j = 0
    while j < channels[i].length() {
      valid = valid && channels[i][j] >= 0.0 && !channels[i][j].is_nan()
      j = j + 1
    }
    i = i + 1
  }
  valid
}

///|
/// Checks that a material table has strictly increasing energies.
pub fn material_energy_grid_increasing(material : Material) -> Bool {
  let mut valid = true
  let mut i = 1
  while i < material.energy_grid.length() {
    valid = valid && material.energy_grid[i] > material.energy_grid[i - 1]
    i = i + 1
  }
  valid
}

///|
/// Returns a detailed material maintenance gate.
pub fn material_maintenance_gate(material : Material) -> QualityGate {
  let audit = audit_material(material)
  let passed = audit.passed &&
    material_channels_nonnegative(material) &&
    material_energy_grid_increasing(material)
  make_quality_gate(
    "material-maintenance",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    material.name,
  )
}

///|
/// Checks that a shielding stack contains no zero-width invalid data.
pub fn layer_dimensions_valid(layers : Array[ShieldingLayer]) -> Bool {
  let mut valid = true
  let mut i = 0
  while i < layers.length() {
    valid = valid &&
      layers[i].thickness >= 0.0 &&
      layers[i].material.density > 0.0
    i = i + 1
  }
  valid
}

///|
/// Returns a stack maintenance gate.
pub fn stack_maintenance_gate(layers : Array[ShieldingLayer]) -> QualityGate {
  let passed = layer_dimensions_valid(layers) && audit_layers(layers).passed
  make_quality_gate(
    "stack-maintenance",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "layers=" + layers.length().to_string(),
  )
}

///|
/// Checks that a transport option set is consistent.
pub fn transport_options_consistent(options : TransportOptions) -> Bool {
  options.histories > 0 &&
  options.batches > 0 &&
  options.batches <= options.histories &&
  options.max_steps > 0 &&
  options.energy_cutoff >= 0.0 &&
  !options.energy_cutoff.is_nan()
}

///|
/// Returns an options maintenance gate.
pub fn transport_options_gate(options : TransportOptions) -> QualityGate {
  let passed = transport_options_consistent(options)
  make_quality_gate(
    "transport-options",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "histories=" + options.histories.to_string(),
  )
}

///|
/// Creates a full input-maintenance report.
pub fn input_maintenance_report(
  material : Material,
  layers : Array[ShieldingLayer],
  options : TransportOptions,
) -> QualityReport {
  let gates = [
    material_maintenance_gate(material),
    stack_maintenance_gate(layers),
    transport_options_gate(options),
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
/// Returns a stable maintenance manifest.
pub fn maintenance_manifest(
  material : Material,
  layers : Array[ShieldingLayer],
  options : TransportOptions,
) -> String {
  "material=" +
  material.name +
  "\nmaterial_checksum=" +
  material.table_checksum().to_string() +
  "\nlayers=" +
  layers.length().to_string() +
  "\nhistories=" +
  options.histories.to_string() +
  "\nvalid=" +
  input_maintenance_report(material, layers, options).release_ready.to_string()
}
