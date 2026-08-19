// Additional job metrics used by scheduling and progress tools.

///|
/// Returns requested job histories.
pub fn job_history_count(job : TransportJob) -> Int {
  job.requested_histories
}

///|
/// Returns completed job histories.
pub fn job_completed_count(summary : JobSummary) -> Int {
  summary.completed_histories
}

///|
/// Returns job elapsed seconds.
pub fn job_elapsed(summary : JobSummary) -> Double {
  summary.elapsed_seconds
}

///|
/// Returns job throughput.
pub fn job_throughput(summary : JobSummary) -> Double {
  summary.histories_per_second
}

///|
/// Returns job transmission.
pub fn job_transmission(summary : JobSummary) -> Double {
  summary.transmission
}

///|
/// Returns job standard error.
pub fn job_standard_error(summary : JobSummary) -> Double {
  summary.standard_error
}

///|
/// Returns job completion status.
pub fn job_completed(summary : JobSummary) -> Bool {
  summary.completed
}

///|
/// Returns job progress from a checkpoint.
pub fn checkpoint_progress(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> Double {
  completion_fraction(checkpoint, job)
}

///|
/// Returns job remaining work.
pub fn checkpoint_remaining(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> Int {
  remaining_histories(checkpoint, job)
}

///|
/// Returns job partition count.
pub fn job_partition_count(job : TransportJob) -> Int {
  job.partitions.length()
}

///|
/// Returns job resource memory.
pub fn job_memory(job : TransportJob) -> Int64 {
  estimate_result_memory_bytes(
    job.requested_histories,
    job.options.layers.length(),
    0,
  )
}

///|
/// Returns job resource seconds.
pub fn job_seconds(job : TransportJob, throughput : Double) -> Double {
  estimate_job_seconds(job, 1.0, throughput)
}

///|
/// Returns job resource status.
pub fn job_resource_status(report : QualityReport) -> String {
  quality_report_status(report)
}

///|
/// Returns a job metric line.
pub fn job_metric_line(job : TransportJob, summary : JobSummary) -> String {
  "histories=" +
  job_history_count(job).to_string() +
  ",completed=" +
  job_completed_count(summary).to_string() +
  ",throughput=" +
  job_throughput(summary).to_string()
}
