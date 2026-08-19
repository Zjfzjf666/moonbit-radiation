// Deterministic transport partitioning, replication, and checkpoint helpers.

///|
/// Derives a stable child seed from a parent seed and partition index.
pub fn derive_partition_seed(seed : Int64, index : Int) -> Int64 {
  let mut value = seed + index.to_int64() * 6364136223846793005L
  value = value ^ (value >> 33)
  value = value * 2862933555777941757L
  value ^ (value >> 29)
}

///|
/// Splits a history count into balanced deterministic partitions.
pub fn partition_histories(
  histories : Int,
  partitions : Int,
  seed : Int64,
) -> Array[JobPartition] {
  let total_histories = histories.max(0)
  let count = partitions.max(1).min(total_histories.max(1))
  let base = if count <= 0 { 0 } else { total_histories / count }
  let remainder = if count <= 0 { 0 } else { total_histories % count }
  let result = []
  let mut first_id = 0
  let mut i = 0
  while i < count {
    let extra = if i < remainder { 1 } else { 0 }
    let local_count = base + extra
    result.push({
      index: i,
      total_partitions: count,
      histories: local_count,
      seed: derive_partition_seed(seed, i),
      first_history_id: first_id,
    })
    first_id = first_id + local_count
    i = i + 1
  }
  result
}

///|
/// Creates a named production transport job.
pub fn TransportJob::new(
  name : String,
  options : TransportOptions,
  partitions : Int,
  created_at : String,
) -> TransportJob {
  let safe_partitions = partitions.max(1).min(options.histories.max(1))
  {
    name,
    options,
    partitions: partition_histories(
      options.histories,
      safe_partitions,
      options.seed,
    ),
    requested_histories: options.histories.max(0),
    created_at,
  }
}

///|
/// Returns the number of histories represented by a job's partitions.
pub fn TransportJob::partitioned_histories(self : TransportJob) -> Int {
  let mut total = 0
  let mut i = 0
  while i < self.partitions.length() {
    total = total + self.partitions[i].histories
    i = i + 1
  }
  total
}

///|
/// Returns a partition by index.
pub fn TransportJob::partition(
  self : TransportJob,
  index : Int,
) -> JobPartition? {
  if index < 0 || index >= self.partitions.length() {
    None
  } else {
    Some(self.partitions[index])
  }
}

///|
/// Returns the options configured for one partition.
pub fn partition_options(
  job : TransportJob,
  partition : JobPartition,
) -> TransportOptions {
  {
    ..job.options,
    histories: partition.histories,
    batches: job.options.batches.min(partition.histories.max(1)),
    seed: partition.seed,
    record_histories: false,
  }
}

///|
/// Runs one deterministic partition and returns its compact result.
pub fn run_partition(
  job : TransportJob,
  partition : JobPartition,
) -> TransportResult {
  run_transport(partition_options(job, partition))
}

///|
/// Runs all partitions in a stable order.
pub fn run_job_partitions(job : TransportJob) -> Array[TransportResult] {
  let result = []
  let mut i = 0
  while i < job.partitions.length() {
    result.push(run_partition(job, job.partitions[i]))
    i = i + 1
  }
  result
}

///|
/// Merges a non-empty array of transport results.
pub fn merge_result_array(results : Array[TransportResult]) -> TransportResult {
  if results.length() == 0 {
    run_transport(
      TransportOptions::defaults(
        SourceConfig::pencil(
          EnergySpectrum::mono(1.0),
          Vector3::zero(),
          Vector3::new(0.0, 0.0, 1.0),
        ),
        [],
      ),
    )
  } else {
    let mut combined = results[0]
    let mut i = 1
    while i < results.length() {
      combined = merge_transport_results(combined, results[i])
      i = i + 1
    }
    combined
  }
}

///|
/// Returns a deterministic checkpoint for completed partitions.
pub fn checkpoint_for_results(
  job : TransportJob,
  results : Array[TransportResult],
) -> CheckpointState {
  let combined = merge_result_array(results)
  let mut histories = 0
  let mut i = 0
  while i < results.length() {
    histories = histories + results[i].histories
    i = i + 1
  }
  let last_seed = if results.length() == 0 {
    job.options.seed
  } else {
    job.partitions[results.length() - 1].seed
  }
  {
    job_name: job.name,
    completed_partitions: results.length(),
    completed_histories: histories,
    accumulated_transmission: combined.transmitted,
    accumulated_absorption: combined.absorbed,
    accumulated_backscatter: combined.backscattered,
    last_seed,
    status: if results.length() >= job.partitions.length() {
      "complete"
    } else {
      "partial"
    },
  }
}

///|
/// Returns whether a checkpoint represents the complete job.
pub fn checkpoint_complete(
  checkpoint : CheckpointState,
  job : TransportJob,
) -> Bool {
  checkpoint.completed_partitions >= job.partitions.length() &&
  checkpoint.completed_histories >= job.partitioned_histories()
}

///|
/// Runs a requested number of independent replicate jobs.
pub fn run_replicates(
  options : TransportOptions,
  replicates : Int,
  seed_stride : Int64,
) -> Array[ReplicateResult] {
  let count = replicates.max(0)
  let result = []
  let mut i = 0
  while i < count {
    let seed = options.seed + i.to_int64() * seed_stride
    let run = run_transport({ ..options, seed, record_histories: false })
    result.push({ index: i, seed, result: run, elapsed_seconds: 0.0 })
    i = i + 1
  }
  result
}

///|
/// Combines replicate results and computes convergence diagnostics.
pub fn summarize_replicates(
  replicates : Array[ReplicateResult],
  sem_tolerance : Double,
) -> ReplicateSummary {
  let transmission = OnlineStatistics::new()
  let deposition = OnlineStatistics::new()
  let transport_results = []
  let mut i = 0
  while i < replicates.length() {
    transmission.add(replicates[i].result.transmission_fraction)
    deposition.add(replicates[i].result.mean_deposited_energy)
    transport_results.push(replicates[i].result)
    i = i + 1
  }
  let combined = merge_result_array(transport_results)
  {
    replicates,
    transmission_statistics: transmission,
    deposition_statistics: deposition,
    combined,
    converged: replicates.length() >= 2 &&
    transmission.standard_error() <= sem_tolerance.abs(),
  }
}

///|
/// Adds replicate batches until an SEM target or maximum is reached.
pub fn adaptive_replicates(
  options : TransportOptions,
  target_sem : Double,
  maximum_replicates : Int,
) -> ReplicateSummary {
  let result = []
  let limit = maximum_replicates.max(0)
  let mut i = 0
  let mut summary = summarize_replicates(result, target_sem)
  while i < limit && !summary.converged {
    let seed = options.seed + i.to_int64() * 104729L
    let run = run_transport({ ..options, seed, record_histories: false })
    result.push({ index: i, seed, result: run, elapsed_seconds: 0.0 })
    summary = summarize_replicates(result, target_sem)
    i = i + 1
  }
  summary
}

///|
/// Returns a completed job summary from a result and elapsed wall time.
pub fn make_job_summary(
  job : TransportJob,
  result : TransportResult,
  elapsed_seconds : Double,
) -> JobSummary {
  let seconds = elapsed_seconds.max(0.0)
  {
    name: job.name,
    requested_histories: job.requested_histories,
    completed_histories: result.histories,
    elapsed_seconds: seconds,
    histories_per_second: if seconds <= 0.0 {
      0.0
    } else {
      result.histories.to_double() / seconds
    },
    transmission: result.transmission_fraction,
    standard_error: result.transmission_sem,
    completed: result.histories >= job.partitioned_histories(),
  }
}

///|
/// Estimates a workload's computational cost from the configured stack.
pub fn job_cost_estimate(job : TransportJob, energy_mev : Double) -> Double {
  transport_cost_proxy(job.options.layers, energy_mev, job.requested_histories).to_double()
}

///|
/// Returns the next unfinished partition index from a checkpoint.
pub fn next_partition_index(
  checkpoint : CheckpointState,
  job : TransportJob,
) -> Int? {
  if checkpoint.completed_partitions >= job.partitions.length() {
    None
  } else {
    Some(checkpoint.completed_partitions)
  }
}

///|
/// Returns the remaining number of histories after a checkpoint.
pub fn remaining_histories(
  checkpoint : CheckpointState,
  job : TransportJob,
) -> Int {
  (job.partitioned_histories() - checkpoint.completed_histories).max(0)
}

///|
/// Creates a resumed job with only unfinished partitions.
pub fn resume_job(
  job : TransportJob,
  checkpoint : CheckpointState,
) -> TransportJob {
  let remaining = []
  let mut i = checkpoint.completed_partitions.max(0)
  while i < job.partitions.length() {
    remaining.push(job.partitions[i])
    i = i + 1
  }
  {
    ..job,
    partitions: remaining,
    requested_histories: remaining_histories(checkpoint, job),
  }
}

///|
/// Returns the fraction of a job completed by a checkpoint.
pub fn completion_fraction(
  checkpoint : CheckpointState,
  job : TransportJob,
) -> Double {
  safe_ratio(
    checkpoint.completed_histories.to_double(),
    job.partitioned_histories().to_double(),
  )
}

///|
/// Returns a stable text record for job metadata.
pub fn transport_job_summary(job : TransportJob) -> String {
  job.name +
  ",histories=" +
  job.requested_histories.to_string() +
  ",partitions=" +
  job.partitions.length().to_string() +
  ",created_at=" +
  job.created_at
}

///|
/// Computes the effective sample size across replicate transmission values.
pub fn replicate_effective_sample_size(
  replicates : Array[ReplicateResult],
) -> Double {
  let values = []
  let mut i = 0
  while i < replicates.length() {
    values.push(replicates[i].result.transmission_fraction)
    i = i + 1
  }
  let variance = array_variance(values, array_mean(values))
  if variance <= 1.0e-30 {
    values.length().to_double()
  } else {
    array_sum(values).abs() *
    array_sum(values).abs() /
    (values.length().to_double() * variance)
  }
}
