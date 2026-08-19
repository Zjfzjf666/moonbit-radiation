// Source-library integrity checks and schedule acceptance gates.

///|
/// Checks that all source lines have physical energies and intensities.
pub fn decay_scheme_physical(scheme : DecayScheme) -> Bool {
  let mut valid = scheme.half_life_seconds > 0.0 &&
    scheme.branching_factor >= 0.0
  let mut i = 0
  while i < scheme.lines.length() {
    valid = valid &&
      scheme.lines[i].energy_mev > 0.0 &&
      scheme.lines[i].intensity >= 0.0
    i = i + 1
  }
  valid
}

///|
/// Returns a source integrity gate.
pub fn source_integrity_gate(scheme : DecayScheme) -> QualityGate {
  let passed = decay_scheme_physical(scheme)
  make_quality_gate(
    "source-integrity",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    scheme.nuclide,
  )
}

///|
/// Checks that source pulse intervals do not overlap.
pub fn pulse_schedule_nonoverlap(pulses : Array[SourcePulse]) -> Bool {
  let mut valid = true
  let mut i = 1
  while i < pulses.length() {
    valid = valid &&
      pulses[i].start_seconds >=
      pulses[i - 1].start_seconds + pulses[i - 1].duration_seconds
    i = i + 1
  }
  valid
}

///|
/// Returns a schedule gate for a pulse train.
pub fn pulse_schedule_gate(pulses : Array[SourcePulse]) -> QualityGate {
  let passed = pulse_schedule_nonoverlap(pulses)
  make_quality_gate(
    "pulse-schedule",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Warning
    },
    "pulses=" + pulses.length().to_string(),
  )
}

///|
/// Computes the total line intensity in a source scheme.
pub fn source_line_intensity(scheme : DecayScheme) -> Double {
  scheme.lines.fold(init=0.0, (total, line) => total + line.intensity.max(0.0))
}

///|
/// Returns a normalized source scheme.
pub fn normalize_decay_scheme(scheme : DecayScheme) -> DecayScheme {
  let total = source_line_intensity(scheme)
  if total <= 0.0 {
    scheme
  } else {
    {
      ..scheme,
      lines: scheme.lines.map(line => {
        ..line,
        intensity: line.intensity / total,
      }),
    }
  }
}

///|
/// Computes a line checksum for source manifest comparisons.
pub fn source_line_checksum(scheme : DecayScheme) -> Double {
  scheme.lines.fold(init=scheme.half_life_seconds, (total, line) => {
    total + line.energy_mev * 17.0 + line.intensity * 31.0
  })
}

///|
/// Returns a source quality report.
pub fn source_quality_report(
  scheme : DecayScheme,
  pulses : Array[SourcePulse],
) -> QualityReport {
  let gates = [source_integrity_gate(scheme), pulse_schedule_gate(pulses)]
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
/// Produces a compact source-quality summary.
pub fn source_quality_summary(
  scheme : DecayScheme,
  pulses : Array[SourcePulse],
) -> String {
  "nuclide=" +
  scheme.nuclide +
  ",lines=" +
  scheme.lines.length().to_string() +
  ",line_intensity=" +
  source_line_intensity(scheme).to_string() +
  ",checksum=" +
  source_line_checksum(scheme).to_string() +
  ",pulses=" +
  pulses.length().to_string()
}
