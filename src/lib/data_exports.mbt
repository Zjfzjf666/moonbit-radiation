// Stable data-export helpers for notebooks, CI artifacts, and downstream tools.

///|
/// Serializes a vector of values with an explicit column name.
pub fn values_csv(column : String, values : Array[Double]) -> String {
  let lines = [column]
  let mut i = 0
  while i < values.length() {
    lines.push(values[i].to_string())
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes a pair profile with explicit headers.
pub fn pair_profile_csv(
  first_name : String,
  second_name : String,
  values : Array[(Double, Double)],
) -> String {
  let lines = [first_name + "," + second_name]
  let mut i = 0
  while i < values.length() {
    lines.push(values[i].0.to_string() + "," + values[i].1.to_string())
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes mesh non-zero voxels in a portable flat table.
pub fn mesh_nonzero_csv(mesh : Mesh3D, threshold : Double) -> String {
  let lines = ["i,j,k,x,y,z,score"]
  let values = mesh.nonzero_values(threshold)
  let mut i = 0
  while i < values.length() {
    let value = values[i]
    lines.push(
      value.index.i.to_string() +
      "," +
      value.index.j.to_string() +
      "," +
      value.index.k.to_string() +
      "," +
      value.center.x.to_string() +
      "," +
      value.center.y.to_string() +
      "," +
      value.center.z.to_string() +
      "," +
      value.score.to_string(),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes job metadata and a checkpoint into a small manifest.
pub fn checkpoint_manifest(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> String {
  "job=" +
  job.name +
  "\nstatus=" +
  checkpoint.status +
  "\ncompleted_partitions=" +
  checkpoint.completed_partitions.to_string() +
  "\ncompleted_histories=" +
  checkpoint.completed_histories.to_string() +
  "\nlast_seed=" +
  checkpoint.last_seed.to_string()
}

///|
/// Serializes response values for a detector energy table.
pub fn detector_response_csv(responses : Array[DetectorResponse]) -> String {
  let lines = [
    "energy_mev,intrinsic_efficiency,geometric_efficiency,full_energy_efficiency,resolution_sigma_mev",
  ]
  let mut i = 0
  while i < responses.length() {
    let response = responses[i]
    lines.push(
      response.energy_mev.to_string() +
      "," +
      response.intrinsic_efficiency.to_string() +
      "," +
      response.geometric_efficiency.to_string() +
      "," +
      response.full_energy_efficiency.to_string() +
      "," +
      response.resolution_sigma_mev.to_string(),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes an optimization candidate list for machine parsing.
pub fn candidates_csv(candidates : Array[OptimizationCandidate]) -> String {
  let lines = ["thickness_cm,mass_g,cost_index,dose_rate,score,feasible"]
  let mut i = 0
  while i < candidates.length() {
    let candidate = candidates[i]
    lines.push(
      candidate.design.total_thickness.to_string() +
      "," +
      candidate.mass_grams.to_string() +
      "," +
      candidate.cost_index.to_string() +
      "," +
      candidate.dose_rate.to_string() +
      "," +
      candidate.score.to_string() +
      "," +
      candidate.feasible.to_string(),
    )
    i = i + 1
  }
  lines.join("\n")
}

///|
/// Serializes an uncertainty interval.
pub fn confidence_interval_csv(interval : ConfidenceInterval) -> String {
  "mean,standard_error,lower_95,upper_95,samples\n" +
  interval.mean.to_string() +
  "," +
  interval.standard_error.to_string() +
  "," +
  interval.lower_95.to_string() +
  "," +
  interval.upper_95.to_string() +
  "," +
  interval.samples.to_string()
}

///|
/// Serializes a calibration result with model coefficients.
pub fn calibration_result_csv(result : CalibrationResult) -> String {
  let lines = [
    "material,scale_factor,r_squared,rmse,max_relative_error,accepted",
  ]
  lines.push(
    result.material_name +
    "," +
    result.scale_factor.to_string() +
    "," +
    result.model.r_squared.to_string() +
    "," +
    result.model.rmse.to_string() +
    "," +
    result.maximum_relative_error.to_string() +
    "," +
    result.accepted.to_string(),
  )
  lines.join("\n")
}

///|
/// Serializes production capability names.
pub fn capabilities_csv() -> String {
  "capability\n" + production_capabilities().join("\n")
}

///|
/// Returns an export index for a run directory.
pub fn export_index(job : TransportJob, result : TransportResult) -> String {
  "job.csv=job_partitions.csv\n" +
  "transport.csv=transport_summary.csv\n" +
  "transport_fingerprint=" +
  result_fingerprint(result) +
  "\njob_fingerprint=" +
  job_fingerprint(job)
}
