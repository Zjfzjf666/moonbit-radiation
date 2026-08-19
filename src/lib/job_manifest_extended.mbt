// Extended job manifests for restart, provenance, and scheduler handoff.

///|
/// Returns a scheduler handoff record.
pub fn scheduler_handoff(
  job : TransportJob,
  checkpoint : CheckpointState,
  resource : QualityReport,
) -> String {
  let next = match next_partition_index(checkpoint, job) {
    Some(index) => index.to_string()
    None => "none"
  }
  "job=" +
  job.name +
  "\nnext_partition=" +
  next +
  "\nremaining_histories=" +
  remaining_histories(checkpoint, job).to_string() +
  "\nresource_status=" +
  quality_report_status(resource) +
  "\nresumable=" +
  checkpoint_resumable(job, checkpoint).to_string()
}

///|
/// Returns partition progress records.
pub fn partition_progress(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> Array[(Int, Int, Double)] {
  let result = []
  let mut completed = checkpoint.completed_histories
  let mut i = checkpoint.completed_partitions
  while i < job.partitions.length() {
    let partition = job.partitions[i]
    result.push((partition.index, completed, job_progress(job, completed)))
    completed = completed + partition.histories
    i = i + 1
  }
  result
}

///|
/// Returns a checkpoint quality gate.
pub fn checkpoint_quality_gate(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> QualityGate {
  let passed = checkpoint.completed_histories <= job.partitioned_histories() &&
    checkpoint.completed_partitions <= job.partitions.length()
  make_quality_gate(
    "checkpoint-state",
    passed,
    AuditSeverity::Error,
    checkpoint.status,
  )
}

///|
/// Builds a restart report for a partially completed job.
pub fn restart_report(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> QualityReport {
  let gate = checkpoint_quality_gate(job, checkpoint)
  {
    gates: [gate],
    passed: gate.passed,
    errors: if gate.passed {
      0
    } else {
      1
    },
    warnings: 0,
    release_ready: gate.passed,
  }
}

///|
/// Returns a stable job provenance table.
pub fn job_provenance_table(job : TransportJob) -> Array[String] {
  [
    "name=" + job.name,
    "created_at=" + job.created_at,
    "seed=" + job.options.seed.to_string(),
    "histories=" + job.requested_histories.to_string(),
    "partitions=" + job.partitions.length().to_string(),
    "fingerprint=" + job_fingerprint(job),
  ]
}

///|
/// Returns whether a checkpoint can be resumed safely.
pub fn checkpoint_resumable(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> Bool {
  checkpoint_quality_gate(job, checkpoint).passed &&
  next_partition_index(checkpoint, job) is Some(_)
}

///|
/// Produces a compact job manifest summary.
pub fn job_manifest_extended_summary(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> String {
  "progress=" +
  completion_fraction(checkpoint, job).to_string() +
  ",remaining=" +
  remaining_histories(checkpoint, job).to_string() +
  ",resumable=" +
  checkpoint_resumable(job, checkpoint).to_string()
}
