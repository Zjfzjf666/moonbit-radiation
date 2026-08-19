// Public constructors and safe adapters for the production API surface.

///|
/// Creates a physical quantity with a stable textual unit.
pub fn physical_quantity(value : Double, unit : String) -> PhysicalQuantity {
  { value, unit }
}

///|
/// Converts an energy quantity to MeV.
pub fn quantity_to_mev(quantity_value : PhysicalQuantity) -> Double {
  let value = quantity_value.value
  match quantity_value.unit {
    "eV" => value * 1.0e-6
    "keV" => value * 1.0e-3
    "MeV" => value
    "J" => value / mev_to_joule
    _ => value
  }
}

///|
/// Creates an inclusive time window after endpoint ordering.
pub fn inclusive_window(
  start_seconds : Double,
  end_seconds : Double,
) -> TimeWindow {
  TimeWindow::new(start_seconds, end_seconds)
}

///|
/// Creates a detector energy window with ordered bounds.
pub fn ordered_energy_window(
  lower_mev : Double,
  upper_mev : Double,
  label : String,
) -> EnergyWindow {
  {
    lower_mev: lower_mev.min(upper_mev),
    upper_mev: lower_mev.max(upper_mev),
    label,
  }
}

///|
/// Creates a protection limit with normalized warning fraction.
pub fn protection_limit(
  name : String,
  annual_limit_gy : Double,
  warning_fraction : Double,
) -> ProtectionLimit {
  ProtectionLimit::new(name, annual_limit_gy, warning_fraction)
}

///|
/// Creates a time-dose point with a non-negative uncertainty.
pub fn time_point(
  time_seconds : Double,
  value : Double,
  uncertainty : Double,
) -> TimeDosePoint {
  { time_seconds, value, uncertainty: uncertainty.abs() }
}

///|
/// Creates a regression point with a finite non-zero weight.
pub fn weighted_point(
  x : Double,
  y : Double,
  weight : Double,
  label : String,
) -> RegressionPoint {
  calibration_point(x, y, weight, label)
}

///|
/// Creates a transport job from standard production defaults.
pub fn standard_transport_job(
  name : String,
  source : SourceConfig,
  layers : Array[ShieldingLayer],
  histories : Int,
  partitions : Int,
  seed : Int64,
  created_at : String,
) -> TransportJob {
  let options = production_options(source, layers, histories, partitions, seed)
  TransportJob::new(name, options, partitions, created_at)
}

///|
/// Creates a regular binned detector spectrum.
pub fn standard_detector_spectrum(
  minimum_mev : Double,
  maximum_mev : Double,
  bins : Int,
  live_time_seconds : Double,
) -> BinnedSpectrum {
  let spectrum = BinnedSpectrum::new(minimum_mev, maximum_mev, bins)
  spectrum.live_time_seconds = live_time_seconds.max(0.0)
  spectrum.real_time_seconds = spectrum.live_time_seconds
  spectrum
}

///|
/// Returns a one-line response for an energy and detector model.
pub fn detector_response_line(
  detector : DetectorModel,
  material : Material,
  energy_mev : Double,
  distance_cm : Double,
) -> String {
  let response = detector_response(detector, material, energy_mev, distance_cm)
  energy_mev.to_string() +
  "," +
  response.intrinsic_efficiency.to_string() +
  "," +
  response.geometric_efficiency.to_string() +
  "," +
  response.full_energy_efficiency.to_string()
}

///|
/// Creates a named dose scenario with safe operational parameters.
pub fn standard_dose_scenario(
  name : String,
  source : SourceConfig,
  layers : Array[ShieldingLayer],
  distance_cm : Double,
  occupancy : Double,
  duration_seconds : Double,
  source_rate_per_second : Double,
) -> DoseScenario {
  DoseScenario::new(
    name, source, layers, distance_cm, occupancy, duration_seconds, source_rate_per_second,
  )
}

///|
/// Creates a mesh with at least one cell per axis.
pub fn standard_mesh(
  minimum : Vector3,
  maximum : Vector3,
  cells_x : Int,
  cells_y : Int,
  cells_z : Int,
) -> Mesh3D {
  Mesh3D::new(minimum, maximum, cells_x.max(1), cells_y.max(1), cells_z.max(1))
}

///|
/// Safely reads a mesh score by coordinate.
pub fn mesh_value(mesh : Mesh3D, i : Int, j : Int, k : Int) -> Double {
  mesh.score_at({ i, j, k })
}

///|
/// Deposits a source event and returns the resulting total score.
pub fn deposit_and_total(
  mesh : Mesh3D,
  point : Vector3,
  score : Double,
) -> Double {
  mesh.deposit(point, score)
  mesh.total_score()
}

///|
/// Returns a release-safe material table audit status.
pub fn material_release_safe(material : Material) -> Bool {
  audit_material(material).passed
}

///|
/// Returns a release-safe shielding stack audit status.
pub fn stack_release_safe(layers : Array[ShieldingLayer]) -> Bool {
  audit_layers(layers).passed
}

///|
/// Returns a stable API capability list for CLI discovery.
pub fn production_capabilities() -> Array[String] {
  [
    "transport", "shielding-design", "source-scheduling", "detector-response", "dose-engineering",
    "mesh-field-scoring", "calibration", "uncertainty-analysis", "quality-gates",
    "csv-reporting",
  ]
}

///|
/// Produces a compact capability line for CLI output.
pub fn production_capabilities_text() -> String {
  production_capabilities().join(",")
}
