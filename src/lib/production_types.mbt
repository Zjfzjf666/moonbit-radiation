// Public domain models used by the production analysis pipeline.

///|
/// Units supported by the physical-quantity helpers.
pub(all) enum EnergyUnit {
  ElectronVolt
  KiloElectronVolt
  MegaElectronVolt
  Joule
} derive(Debug, Eq)

///|
/// Length units used by geometry and shielding reports.
pub(all) enum LengthUnit {
  Millimeter
  Centimeter
  Meter
} derive(Debug, Eq)

///|
/// Time units used by source schedules and dose accumulation.
pub(all) enum TimeUnit {
  Second
  Minute
  Hour
  Day
} derive(Debug, Eq)

///|
/// A scalar with an explicit physical unit.
pub(all) struct PhysicalQuantity {
  value : Double
  unit : String
} derive(Debug)

///|
/// A two-by-two matrix for compact covariance and calibration operations.
pub(all) struct Matrix2 {
  a11 : Double
  a12 : Double
  a21 : Double
  a22 : Double
} derive(Debug)

///|
/// A three-by-three matrix for rotations and covariance propagation.
pub(all) struct Matrix3 {
  a11 : Double
  a12 : Double
  a13 : Double
  a21 : Double
  a22 : Double
  a23 : Double
  a31 : Double
  a32 : Double
  a33 : Double
} derive(Debug)

///|
/// An affine transform consisting of a linear part and a translation.
pub(all) struct AffineTransform {
  linear : Matrix3
  translation : Vector3
} derive(Debug)

///|
/// A ray in world coordinates.
pub(all) struct Ray3D {
  origin : Vector3
  direction : Vector3
} derive(Debug)

///|
/// An infinite plane represented by a point and an outward normal.
pub(all) struct Plane3D {
  point : Vector3
  normal : Vector3
} derive(Debug)

///|
/// A finite sphere descriptor.
pub(all) struct Sphere3D {
  center : Vector3
  radius : Double
} derive(Debug)

///|
/// An axis-aligned box descriptor.
pub(all) struct Box3D {
  minimum : Vector3
  maximum : Vector3
} derive(Debug)

///|
/// A finite cylinder aligned with an arbitrary axis.
pub(all) struct Cylinder3D {
  center : Vector3
  axis : Vector3
  radius : Double
  half_length : Double
} derive(Debug)

///|
/// A ray hit record with a sorted entry and exit interval.
pub(all) struct RayHit {
  entry : Double
  exit : Double
  point : Vector3
  normal : Vector3
  surface : String
  intersects : Bool
} derive(Debug)

///|
/// A voxel coordinate in a structured three-dimensional mesh.
pub(all) struct VoxelIndex {
  i : Int
  j : Int
  k : Int
} derive(Debug, Eq)

///|
/// A three-dimensional score grid for dose and fluence fields.
pub(all) struct Mesh3D {
  minimum : Vector3
  maximum : Vector3
  cells_x : Int
  cells_y : Int
  cells_z : Int
  mut scores : Array[Double]
} derive(Debug)

///|
/// A score attached to a voxel coordinate.
pub(all) struct VoxelValue {
  index : VoxelIndex
  center : Vector3
  score : Double
} derive(Debug)

///|
/// One discrete photon line in a decay or source scheme.
pub(all) struct DecayLine {
  energy_mev : Double
  intensity : Double
  label : String
} derive(Debug)

///|
/// A normalized decay scheme with a half-life and photon lines.
pub(all) struct DecayScheme {
  nuclide : String
  half_life_seconds : Double
  lines : Array[DecayLine]
  branching_factor : Double
} derive(Debug)

///|
/// Activity sampled at a time coordinate.
pub(all) struct ActivitySample {
  time_seconds : Double
  activity_bq : Double
  emitted_rate : Double
} derive(Debug)

///|
/// A time-limited source pulse with a reproducible seed.
pub(all) struct SourcePulse {
  start_seconds : Double
  duration_seconds : Double
  activity_bq : Double
  seed : Int64
} derive(Debug)

///|
/// An inclusive time window for integration and reporting.
pub(all) struct TimeWindow {
  start_seconds : Double
  end_seconds : Double
} derive(Debug)

///|
/// Detector model families supported by response calculations.
pub(all) enum DetectorKind {
  Scintillator
  Semiconductor
  IonChamber
  ProportionalCounter
  Generic
} derive(Debug, Eq)

///|
/// A detector response model with calibration and efficiency parameters.
pub(all) struct DetectorModel {
  name : String
  kind : DetectorKind
  density : Double
  thickness_cm : Double
  active_area_cm2 : Double
  resolution_fwhm_mev : Double
  efficiency_scale : Double
  dead_time_seconds : Double
} derive(Debug)

///|
/// A closed energy window used for region-of-interest counting.
pub(all) struct EnergyWindow {
  lower_mev : Double
  upper_mev : Double
  label : String
} derive(Debug)

///|
/// A single detector response value at one photon energy.
pub(all) struct DetectorResponse {
  energy_mev : Double
  intrinsic_efficiency : Double
  geometric_efficiency : Double
  full_energy_efficiency : Double
  resolution_sigma_mev : Double
} derive(Debug)

///|
/// A binned detector spectrum.
pub(all) struct SpectrumBin {
  lower_mev : Double
  upper_mev : Double
  mut counts : Double
  mut weighted_energy : Double
} derive(Debug)

///|
/// A mutable collection of detector spectrum bins.
pub(all) struct BinnedSpectrum {
  bins : Array[SpectrumBin]
  mut live_time_seconds : Double
  mut real_time_seconds : Double
} derive(Debug)

///|
/// Dead-time models used for count-rate correction.
pub(all) enum DeadTimeModel {
  NonParalyzable
  Paralyzable
} derive(Debug, Eq)

///|
/// Summary statistics for a detector count acquisition.
pub(all) struct CountSummary {
  gross_counts : Double
  background_counts : Double
  net_counts : Double
  live_time_seconds : Double
  count_rate_per_second : Double
  standard_deviation : Double
} derive(Debug)

///|
/// A deterministic partition of a Monte Carlo workload.
pub(all) struct JobPartition {
  index : Int
  total_partitions : Int
  histories : Int
  seed : Int64
  first_history_id : Int
} derive(Debug)

///|
/// A production transport job and its reproducibility metadata.
pub(all) struct TransportJob {
  name : String
  options : TransportOptions
  partitions : Array[JobPartition]
  requested_histories : Int
  created_at : String
} derive(Debug)

///|
/// Checkpoint state for a resumable transport workload.
pub(all) struct CheckpointState {
  job_name : String
  completed_partitions : Int
  completed_histories : Int
  accumulated_transmission : Int
  accumulated_absorption : Int
  accumulated_backscatter : Int
  last_seed : Int64
  status : String
} derive(Debug)

///|
/// A compact summary of a completed job.
pub(all) struct JobSummary {
  name : String
  requested_histories : Int
  completed_histories : Int
  elapsed_seconds : Double
  histories_per_second : Double
  transmission : Double
  standard_error : Double
  completed : Bool
} derive(Debug)

///|
/// One independent replicate used for convergence and uncertainty analysis.
pub(all) struct ReplicateResult {
  index : Int
  seed : Int64
  result : TransportResult
  elapsed_seconds : Double
} derive(Debug)

///|
/// Aggregate statistics over independent transport replicates.
pub(all) struct ReplicateSummary {
  replicates : Array[ReplicateResult]
  transmission_statistics : OnlineStatistics
  deposition_statistics : OnlineStatistics
  combined : TransportResult
  converged : Bool
} derive(Debug)

///|
/// A measured or calculated point used for regression and calibration.
pub(all) struct RegressionPoint {
  x : Double
  y : Double
  weight : Double
  label : String
} derive(Debug)

///|
/// A linear or polynomial regression model.
pub(all) struct RegressionModel {
  coefficients : Array[Double]
  r_squared : Double
  rmse : Double
  samples : Int
  valid : Bool
} derive(Debug)

///|
/// A material calibration result with residual diagnostics.
pub(all) struct CalibrationResult {
  material_name : String
  scale_factor : Double
  model : RegressionModel
  residuals : Array[Double]
  maximum_relative_error : Double
  accepted : Bool
} derive(Debug)

///|
/// A named validation case with a tolerance and measured output.
pub(all) struct ValidationCase {
  name : String
  expected : Double
  observed : Double
  absolute_tolerance : Double
  relative_tolerance : Double
} derive(Debug)

///|
/// A validation report suitable for CI and release gates.
pub(all) struct ValidationReport {
  cases : Array[ValidationCase]
  passed : Int
  failed : Int
  maximum_relative_error : Double
  accepted : Bool
} derive(Debug)

///|
/// A constraint used by the production shielding optimizer.
pub(all) enum DesignConstraint {
  MaximumThickness(Double)
  MaximumMass(Double)
  MaximumArealDensity(Double)
  TargetTransmission(Double)
  MinimumTransmission(Double)
} derive(Debug, Eq)

///|
/// Objective terms used to rank engineering candidates.
pub(all) enum DesignObjective {
  MinimizeThickness
  MinimizeMass
  MinimizeCost
  MinimizeDose
  Balanced
} derive(Debug, Eq)

///|
/// A scored candidate in a multi-objective design search.
pub(all) struct OptimizationCandidate {
  design : ShieldingDesign
  mass_grams : Double
  cost_index : Double
  dose_rate : Double
  score : Double
  feasible : Bool
} derive(Debug)

///|
/// Output of an optimizer including Pareto and selected candidates.
pub(all) struct OptimizationReport {
  candidates : Array[OptimizationCandidate]
  pareto_front : Array[OptimizationCandidate]
  selected : OptimizationCandidate?
  objective : DesignObjective
  iterations : Int
  converged : Bool
} derive(Debug)

///|
/// A source-and-shielding exposure scenario for protection estimates.
pub(all) struct DoseScenario {
  name : String
  source : SourceConfig
  layers : Array[ShieldingLayer]
  distance_cm : Double
  occupancy : Double
  duration_seconds : Double
  source_rate_per_second : Double
} derive(Debug)

///|
/// A dose limit attached to a named population or work area.
pub(all) struct ProtectionLimit {
  name : String
  annual_limit_gy : Double
  warning_fraction : Double
} derive(Debug)

///|
/// A radiation-protection report for one scenario.
pub(all) struct ExposureReport {
  scenario_name : String
  unshielded_dose_gy : Double
  shielded_dose_gy : Double
  reduction_fraction : Double
  annualized_dose_gy : Double
  limit : ProtectionLimit
  within_limit : Bool
} derive(Debug)

///|
/// A time series point for activity, fluence, or dose rate.
pub(all) struct TimeDosePoint {
  time_seconds : Double
  value : Double
  uncertainty : Double
} derive(Debug)

///|
/// A sorted time series with integrated and peak values.
pub(all) struct TimeDoseSeries {
  points : Array[TimeDosePoint]
  integral : Double
  peak : Double
  peak_time_seconds : Double
} derive(Debug)

///|
/// One release or acceptance quality gate.
pub(all) struct QualityGate {
  name : String
  passed : Bool
  severity : AuditSeverity
  message : String
} derive(Debug)

///|
/// A collection of quality gates and release metadata.
pub(all) struct QualityReport {
  gates : Array[QualityGate]
  passed : Bool
  errors : Int
  warnings : Int
  release_ready : Bool
} derive(Debug)
