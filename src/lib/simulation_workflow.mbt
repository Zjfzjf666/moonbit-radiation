// End-to-end workflow composition for reproducible transport studies.

///|
/// Creates a validated source configuration with a normalized spectrum.
pub fn normalized_source_config(
  spectrum : EnergySpectrum,
  position : Vector3,
  direction : Vector3,
  shape : BeamShape,
  weight : Double,
) -> SourceConfig {
  {
    spectrum: spectrum.normalize(),
    position,
    direction: direction.normalize(),
    shape,
    weight: weight.max(0.0),
  }
}

///|
/// Creates production transport options from a source and shielding stack.
pub fn production_options(
  source : SourceConfig,
  layers : Array[ShieldingLayer],
  histories : Int,
  batches : Int,
  seed : Int64,
) -> TransportOptions {
  {
    source,
    layers,
    histories: histories.max(1),
    batches: recommended_batch_count(histories.max(1), batches),
    seed,
    energy_cutoff: 0.001,
    max_steps: 10000,
    record_histories: false,
    history_limit: 0,
  }
}

///|
/// Runs a production workflow and returns result plus quality report.
pub fn run_production_workflow(
  options : TransportOptions,
  validation : ValidationReport,
  convergence : Bool,
) -> (TransportResult, QualityReport) {
  let result = run_transport(options)
  let quality = production_quality_report(
    options.layers,
    result,
    validation,
    convergence,
  )
  (result, quality)
}

///|
/// Runs independent replicates and creates a quality-gated summary.
pub fn run_replicated_workflow(
  options : TransportOptions,
  validation : ValidationReport,
  target_sem : Double,
  maximum_replicates : Int,
) -> (ReplicateSummary, QualityReport) {
  let summary = adaptive_replicates(options, target_sem, maximum_replicates)
  let quality = production_quality_report(
    options.layers,
    summary.combined,
    validation,
    summary.converged,
  )
  (summary, quality)
}

///|
/// Converts a transport result into a mesh field with history normalization.
pub fn result_to_field(
  result : TransportResult,
  minimum : Vector3,
  maximum : Vector3,
  cells_x : Int,
  cells_y : Int,
  cells_z : Int,
) -> Mesh3D {
  let mesh = Mesh3D::new(minimum, maximum, cells_x, cells_y, cells_z)
  let depth = if result.energy_deposition.length() == 0 {
    1.0
  } else {
    result.energy_deposition.length().to_double()
  }
  let z_size = mesh.cell_size().z
  let mut i = 0
  while i < result.energy_deposition.length() {
    let position = Vector3::new(
      0.0,
      0.0,
      minimum.z + (i.to_double() + 0.5) * z_size.min(maximum.z - minimum.z),
    )
    mesh.deposit(position, result.energy_deposition[i] / depth)
    i = i + 1
  }
  mesh
}

///|
/// Builds a depth dose series from a transport result.
pub fn result_depth_series(
  result : TransportResult,
  layer_thickness_cm : Double,
) -> TimeDoseSeries {
  let points = []
  let mut i = 0
  while i < result.energy_deposition.length() {
    points.push({
      time_seconds: i.to_double() * layer_thickness_cm.max(0.0),
      value: result.energy_deposition[i],
      uncertainty: result.transmission_sem,
    })
    i = i + 1
  }
  make_time_dose_series(points)
}

///|
/// Creates a job, runs partitions, and returns a checkpoint and merged result.
pub fn run_partitioned_workflow(
  name : String,
  options : TransportOptions,
  partitions : Int,
  created_at : String,
) -> (TransportJob, Array[TransportResult], CheckpointState, TransportResult) {
  let job = TransportJob::new(name, options, partitions, created_at)
  let results = run_job_partitions(job)
  let checkpoint = checkpoint_for_results(job, results)
  let combined = merge_result_array(results)
  (job, results, checkpoint, combined)
}

///|
/// Returns an exposure report from a scenario and a transport result.
pub fn workflow_exposure_report(
  scenario : DoseScenario,
  result : TransportResult,
  limit : ProtectionLimit,
) -> ExposureReport {
  ignore(result)
  let material = if scenario.layers.length() == 0 {
    Material::air()
  } else {
    scenario.layers[0].material
  }
  apply_protection_limit(evaluate_exposure(scenario, material, 1.0, 1.0), limit)
}

///|
/// Returns whether a job result can be accepted by release gates.
pub fn workflow_release_ready(
  report : QualityReport,
  result : TransportResult,
) -> Bool {
  report.release_ready &&
  history_conservation_gate(result) &&
  result.transmission_fraction >= 0.0 &&
  result.transmission_fraction <= 1.0
}

///|
/// Builds a complete workflow manifest from all major artifacts.
pub fn workflow_manifest(
  job : TransportJob,
  result : TransportResult,
  quality : QualityReport,
  calibration : CalibrationResult,
) -> String {
  transport_job_summary(job) +
  "\n" +
  transport_summary_text(result) +
  "\nquality=" +
  quality_report_status(quality) +
  "\ncalibration=" +
  calibration_summary(calibration)
}

///|
/// Returns a stable estimate of source histories required for a target SEM.
pub fn histories_for_target_sem(
  transmission : Double,
  target_sem : Double,
) -> Int {
  let variance = transmission * (1.0 - transmission).max(0.0)
  if target_sem <= 0.0 {
    0
  } else {
    (variance / (target_sem * target_sem)).ceil().to_int().max(1)
  }
}

///|
/// Returns the next job size after observing a measured SEM.
pub fn adaptive_history_request(
  current_histories : Int,
  observed_sem : Double,
  target_sem : Double,
) -> Int {
  if observed_sem <= 0.0 || target_sem <= 0.0 {
    current_histories.max(1)
  } else {
    (current_histories.max(1).to_double() *
    (observed_sem / target_sem) *
    (observed_sem / target_sem))
    .ceil()
    .to_int()
    .max(current_histories.max(1))
  }
}

///|
/// Produces a compact workflow status for CLI output.
pub fn workflow_status(
  job : TransportJob,
  result : TransportResult,
  quality : QualityReport,
) -> String {
  "job=" +
  job.name +
  ",completed=" +
  (result.histories >= job.requested_histories).to_string() +
  ",transmission=" +
  result.transmission_fraction.to_string() +
  ",status=" +
  quality_report_status(quality)
}
