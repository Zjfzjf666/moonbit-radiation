// Public data types for geometry, sources, statistics, and engineering reports.

///|
/// A closed interval in photon energy, measured in MeV.
pub(all) struct EnergyInterval {
  lower : Double
  upper : Double
} derive(Debug)

///|
/// A geometric boundary between two slab layers.
pub(all) struct LayerBoundary {
  index : Int
  start_z : Double
  end_z : Double
  material_name : String
} derive(Debug)

///|
/// A validated view of an ordered one-dimensional shielding assembly.
pub(all) struct LayerStack {
  layers : Array[ShieldingLayer]
  boundaries : Array[LayerBoundary]
  total_thickness : Double
} derive(Debug)

///|
/// Result of locating a point in a layered slab.
pub(all) enum LayerLocation {
  OutsideBefore
  Inside(index~ : Int, depth~ : Double)
  OutsideAfter
} derive(Debug, Eq)

///|
/// A directional intersection with the next slab boundary.
pub(all) struct BoundaryDistance {
  distance : Double
  boundary_z : Double
  leaving_index : Int
  direction : Int
} derive(Debug)

///|
/// How a source distributes initial particle directions.
pub(all) enum BeamShape {
  Pencil
  Isotropic
  Cone(half_angle~ : Double)
  Planar(half_width~ : Double)
} derive(Debug, Eq)

///|
/// A discrete energy line and its relative probability.
pub(all) struct EnergyLine {
  energy : Double
  probability : Double
} derive(Debug)

///|
/// A normalized discrete photon spectrum.
pub(all) struct EnergySpectrum {
  lines : Array[EnergyLine]
  total_probability : Double
} derive(Debug)

///|
/// Description of a photon source used by the extended transport API.
pub(all) struct SourceConfig {
  spectrum : EnergySpectrum
  position : Vector3
  direction : Vector3
  shape : BeamShape
  weight : Double
} derive(Debug)

///|
/// Options for the production-oriented transport runner.
pub(all) struct TransportOptions {
  source : SourceConfig
  layers : Array[ShieldingLayer]
  mut histories : Int
  mut batches : Int
  seed : Int64
  energy_cutoff : Double
  max_steps : Int
  mut record_histories : Bool
  mut history_limit : Int
} derive(Debug)

///|
/// A single scored interaction in an extended particle history.
pub(all) struct TransportEvent {
  step_index : Int
  layer_index : Int
  position : Vector3
  incoming_energy : Double
  outgoing_energy : Double
  deposited_energy : Double
  interaction : InteractionType
} derive(Debug)

///|
/// A richer history than the compact legacy `ParticleHistory` record.
pub(all) struct TransportHistory {
  id : Int
  status : ParticleStatus
  initial_energy : Double
  final_energy : Double
  path_length : Double
  deposited_energy : Double
  events : Array[TransportEvent]
} derive(Debug)

///|
/// Interaction counts accumulated per layer.
pub(all) struct InteractionTally {
  mut photoelectric : Int
  mut compton : Int
  mut pair_production : Int
  mut virtual_collisions : Int
  mut boundary_crossings : Int
} derive(Debug)

///|
/// Summary returned by the extended transport runner.
pub(all) struct TransportResult {
  histories : Int
  transmitted : Int
  absorbed : Int
  backscattered : Int
  cutoff : Int
  transmission_fraction : Double
  transmission_sem : Double
  mean_transmitted_energy : Double
  mean_deposited_energy : Double
  energy_deposition : Array[Double]
  interaction_tallies : Array[InteractionTally]
  recorded_histories : Array[TransportHistory]
} derive(Debug)

///|
/// A confidence interval for a sample mean.
pub(all) struct ConfidenceInterval {
  mean : Double
  standard_error : Double
  lower_95 : Double
  upper_95 : Double
  samples : Int
} derive(Debug)

///|
/// Incremental statistics that can be merged across batches.
pub(all) struct OnlineStatistics {
  mut samples : Int
  mut sum : Double
  mut sum_squares : Double
  mut minimum : Double
  mut maximum : Double
} derive(Debug)

///|
/// A fixed-width histogram for scored photon energies or depths.
pub(all) struct Histogram {
  lower : Double
  upper : Double
  bin_width : Double
  counts : Array[Int]
  mut underflow : Int
  mut overflow : Int
} derive(Debug)

///|
/// A dose estimate for one shielding layer.
pub(all) struct LayerDose {
  layer_index : Int
  material_name : String
  deposited_energy_mev_per_history : Double
  mass_grams : Double
  dose_gy_per_history : Double
  dose_rate_gy_per_hour : Double
} derive(Debug)

///|
/// A complete dosimetry report for a simulated assembly.
pub(all) struct DoseReport {
  source_rate_per_second : Double
  beam_area_cm2 : Double
  layers : Array[LayerDose]
  total_dose_gy_per_hour : Double
} derive(Debug)

///|
/// A candidate shielding design evaluated against a transmission target.
pub(all) struct ShieldingDesign {
  layers : Array[ShieldingLayer]
  total_thickness : Double
  optical_depth : Double
  transmission : Double
  meets_target : Bool
} derive(Debug)

///|
/// Summary of a deterministic design search.
pub(all) struct DesignSearchResult {
  target_transmission : Double
  candidates_evaluated : Int
  best_design : ShieldingDesign?
  feasible : Bool
} derive(Debug)

///|
/// One measured benchmark sample.
pub(all) struct BenchmarkMeasurement {
  name : String
  histories : Int
  elapsed_millis : Double
  histories_per_second : Double
  transmission_fraction : Double
  transmission_sem : Double
} derive(Debug)

///|
/// Benchmark suite output suitable for README or CI logs.
pub(all) struct BenchmarkReport {
  toolchain : String
  measurements : Array[BenchmarkMeasurement]
} derive(Debug)

///|
/// One point in an energy-response curve.
pub(all) struct EnergyCurvePoint {
  energy : Double
  transmission : Double
  buildup_transmission : Double
  attenuation_db : Double
} derive(Debug)

///|
/// A sampled response curve for a fixed shielding assembly.
pub(all) struct EnergyCurve {
  points : Array[EnergyCurvePoint]
  minimum_transmission : Double
  maximum_transmission : Double
} derive(Debug)

///|
/// Configuration for a logarithmic or linear energy scan.
pub(all) struct EnergyScanConfig {
  minimum_energy : Double
  maximum_energy : Double
  samples : Int
  logarithmic : Bool
} derive(Debug)

///|
/// A finite-difference sensitivity result.
pub(all) struct SensitivityPoint {
  parameter : String
  baseline : Double
  perturbed : Double
  response_baseline : Double
  response_perturbed : Double
  derivative : Double
  relative_sensitivity : Double
} derive(Debug)

///|
/// Collection of response sensitivities.
pub(all) struct SensitivityReport {
  baseline_response : Double
  points : Array[SensitivityPoint]
} derive(Debug)

///|
/// Severity used by physical audits.
pub(all) enum AuditSeverity {
  Info
  Warning
  Error
} derive(Debug, Eq)

///|
/// One physical or configuration audit finding.
pub(all) struct AuditFinding {
  severity : AuditSeverity
  code : String
  message : String
  layer_index : Int
  value : Double
} derive(Debug)

///|
/// Report containing all audit findings.
pub(all) struct AuditReport {
  passed : Bool
  findings : Array[AuditFinding]
  checked_layers : Int
} derive(Debug)

///|
/// Uniform one-dimensional scoring mesh along z.
pub(all) struct Mesh1D {
  start : Double
  end : Double
  cell_width : Double
  scores : Array[Double]
  counts : Array[Int]
} derive(Debug)

///|
/// Uniform two-dimensional scoring mesh on the transverse plane.
pub(all) struct Mesh2D {
  min_x : Double
  max_x : Double
  min_y : Double
  max_y : Double
  cells_x : Int
  cells_y : Int
  scores : Array[Double]
  counts : Array[Int]
} derive(Debug)

///|
/// Weight window used by Russian roulette and splitting policies.
pub(all) struct WeightWindow {
  minimum : Double
  maximum : Double
} derive(Debug)

///|
/// Variance-reduction controls independent of the default analog runner.
pub(all) struct VarianceReductionConfig {
  window : WeightWindow
  russian_roulette : Bool
  forced_collision : Bool
  survival_biasing : Bool
} derive(Debug)

///|
/// Result of applying a weight policy to one particle.
pub(all) struct WeightedParticle {
  alive : Bool
  weight : Double
  split_count : Int
  roulette_probability : Double
} derive(Debug)

///|
/// A weighted transmission estimate and its second moment.
pub(all) struct WeightedEstimate {
  mut histories : Int
  mut sum_weight : Double
  mut sum_weight_squared : Double
  mut sum_energy : Double
  mut mean_weight : Double
  mut standard_error : Double
} derive(Debug)

///|
/// A finite rectangular aperture used for beam and footprint calculations.
pub(all) struct RectangularAperture {
  half_width : Double
  half_height : Double
  center : Vector3
  normal : Vector3
} derive(Debug)

///|
/// A cylindrical geometry descriptor.
pub(all) struct CylinderGeometry {
  radius : Double
  length : Double
  center : Vector3
  axis : Vector3
} derive(Debug)

///|
/// A ray intersection interval.
pub(all) struct RayInterval {
  entry : Double
  exit : Double
  intersects : Bool
} derive(Debug)

///|
/// Analytical assessment for a complete shielding assembly.
pub(all) struct ShieldingAssessment {
  energy : Double
  total_thickness : Double
  areal_density : Double
  narrow_transmission : Double
  buildup_transmission : Double
  buildup_multiplier : Double
  optical_depth : Double
} derive(Debug)

///|
/// Material metrics presented side-by-side for engineering selection.
pub(all) struct MaterialMetric {
  material_name : String
  density : Double
  linear_mu : Double
  hvl : Double
  tvl : Double
  required_thickness : Double
} derive(Debug)

///|
/// A planned Monte Carlo workload and its anticipated binomial error.
pub(all) struct MonteCarloPlan {
  histories : Int
  batches : Int
  anticipated_sem : Double
  memory_history_limit : Int
  record_histories : Bool
} derive(Debug)

///|
/// A side-by-side analytical and sampled transmission comparison.
pub(all) struct ComparisonReport {
  energy : Double
  analytical_transmission : Double
  analytical_buildup : Double
  monte_carlo_transmission : Double
  monte_carlo_sem : Double
  relative_difference : Double
  within_two_sem : Bool
} derive(Debug)

///|
/// A compact cross-section snapshot for logs and notebooks.
pub(all) struct CrossSectionSnapshot {
  material_name : String
  energy : Double
  total : Double
  photoelectric : Double
  compton : Double
  pair_production : Double
  dominant : InteractionType
} derive(Debug)

///|
/// Summary of a deterministic uncertainty propagation sample.
pub(all) struct UncertaintyEstimate {
  samples : Int
  mean_response : Double
  standard_deviation : Double
  lower_95 : Double
  upper_95 : Double
  minimum : Double
  maximum : Double
} derive(Debug)

///|
/// One point in a parameter-response sweep.
pub(all) struct ParameterSweepPoint {
  parameter : Double
  response : Double
  optical_depth : Double
} derive(Debug)

///|
/// Aggregate counts by interaction channel.
pub(all) struct EventSummary {
  mut source : Int
  mut photoelectric : Int
  mut compton : Int
  mut pair_production : Int
  mut transmit : Int
  mut escape : Int
} derive(Debug)

///|
/// Energy bookkeeping for a sampled transport run.
pub(all) struct EnergyBalance {
  incident_mev : Double
  transmitted_mev : Double
  deposited_mev : Double
  escaped_mev : Double
  residual_mev : Double
  relative_residual : Double
  passed : Bool
} derive(Debug)

///|
/// Quality indicators used in acceptance and scientific reports.
pub(all) struct QualityMetrics {
  probability_conservation : Bool
  energy_conservation : Bool
  geometry_valid : Bool
  tally_dimensions_valid : Bool
  warnings : Int
  errors : Int
} derive(Debug)

///|
/// One point in a depth-dose profile.
pub(all) struct DepthDosePoint {
  depth_cm : Double
  deposited_mev_per_history : Double
  dose_gy_per_hour : Double
} derive(Debug)

///|
/// Depth-dose profile derived from a uniform scoring mesh.
pub(all) struct DepthDoseProfile {
  points : Array[DepthDosePoint]
  integral_dose_gy_per_hour : Double
  peak_depth_cm : Double
  peak_dose_gy_per_hour : Double
} derive(Debug)
