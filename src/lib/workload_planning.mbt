// Resource planning and deterministic schedules for large transport jobs.

///|
/// Estimates bytes required for a compact scored transport run.
pub fn estimate_result_memory_bytes(
  histories : Int,
  layers : Int,
  recorded_events_per_history : Int,
) -> Int64 {
  let base = histories.max(0).to_int64() * 64L
  let layer_bytes = histories.max(0).to_int64() * layers.max(0).to_int64() * 8L
  let event_bytes = histories.max(0).to_int64() *
    recorded_events_per_history.max(0).to_int64() *
    48L
  base + layer_bytes + event_bytes
}

///|
/// Estimates a conservative wall-time budget from a calibrated cost proxy.
pub fn estimate_job_seconds(
  job : TransportJob,
  energy_mev : Double,
  histories_per_second : Double,
) -> Double {
  let throughput = histories_per_second.max(1.0e-9)
  job_cost_estimate(job, energy_mev) / throughput
}

///|
/// Returns a batch count constrained by histories and an operator preference.
pub fn recommended_batch_count(histories : Int, preferred_batches : Int) -> Int {
  histories.max(1).min(preferred_batches.max(1))
}

///|
/// Returns balanced batch sizes whose sum equals the requested history count.
pub fn balanced_batch_sizes(histories : Int, batches : Int) -> Array[Int] {
  let total = histories.max(0)
  let count = recommended_batch_count(total, batches)
  let base = if count == 0 { 0 } else { total / count }
  let remainder = if count == 0 { 0 } else { total % count }
  let result = []
  let mut i = 0
  while i < count {
    let extra = if i < remainder { 1 } else { 0 }
    result.push(base + extra)
    i = i + 1
  }
  result
}

///|
/// Converts batch sizes into cumulative history boundaries.
pub fn batch_boundaries(sizes : Array[Int]) -> Array[Int] {
  let result = [0]
  let mut total = 0
  let mut i = 0
  while i < sizes.length() {
    total = total + sizes[i].max(0)
    result.push(total)
    i = i + 1
  }
  result
}

///|
/// Returns a normalized allocation for energy strata.
pub fn allocate_energy_strata(
  histories : Int,
  energies : Array[Double],
  weights : Array[Double],
) -> Array[(Double, Int)] {
  if energies.length() == 0 {
    return []
  }
  let safe_weights = []
  let mut total = 0.0
  let mut i = 0
  while i < energies.length() {
    let weight = if i < weights.length() { weights[i].max(0.0) } else { 1.0 }
    safe_weights.push(weight)
    total = total + weight
    i = i + 1
  }
  let result = []
  let mut allocated = 0
  i = 0
  while i < energies.length() {
    let count = if total <= 0.0 {
      0
    } else {
      (histories.max(0).to_double() * safe_weights[i] / total).floor().to_int()
    }
    result.push((energies[i], count))
    allocated = allocated + count
    i = i + 1
  }
  let mut remainder = histories.max(0) - allocated
  i = 0
  while remainder > 0 && result.length() > 0 {
    let (energy, count) = result[i % result.length()]
    result[i % result.length()] = (energy, count + 1)
    remainder = remainder - 1
    i = i + 1
  }
  result
}

///|
/// Creates one job per energy stratum with deterministic child seeds.
pub fn stratified_jobs(
  base_name : String,
  options : TransportOptions,
  energies : Array[Double],
  weights : Array[Double],
  created_at : String,
) -> Array[TransportJob] {
  let allocation = allocate_energy_strata(options.histories, energies, weights)
  let result = []
  let mut i = 0
  while i < allocation.length() {
    let (energy, histories) = allocation[i]
    let spectrum = EnergySpectrum::mono(energy)
    let source = { ..options.source, spectrum, }
    let local_options = {
      ..options,
      source,
      histories: histories.max(1),
      batches: recommended_batch_count(histories.max(1), options.batches),
      seed: derive_partition_seed(options.seed, i),
    }
    result.push(
      TransportJob::new(
        base_name + "-" + i.to_string(),
        local_options,
        1,
        created_at,
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Returns an adaptive partition count based on memory and wall-time budgets.
pub fn recommend_partition_count(
  job : TransportJob,
  energy_mev : Double,
  histories_per_second : Double,
  memory_limit_bytes : Int64,
  seconds_limit : Double,
) -> Int {
  let memory_per_history = estimate_result_memory_bytes(
    1,
    job.options.layers.length(),
    0,
  ).max(1L)
  let memory_partitions = if memory_limit_bytes <= 0L {
    1
  } else {
    (memory_limit_bytes / (memory_per_history * 1024L).max(1L)).to_int().max(1)
  }
  let time = estimate_job_seconds(job, energy_mev, histories_per_second)
  let time_partitions = if seconds_limit <= 0.0 {
    1
  } else {
    (time / seconds_limit).ceil().to_int().max(1)
  }
  memory_partitions.max(time_partitions).min(job.requested_histories.max(1))
}

///|
/// Builds a job with a recommended partition count.
pub fn planned_job(
  name : String,
  options : TransportOptions,
  energy_mev : Double,
  histories_per_second : Double,
  memory_limit_bytes : Int64,
  seconds_limit : Double,
  created_at : String,
) -> TransportJob {
  let provisional = TransportJob::new(name, options, 1, created_at)
  let partitions = recommend_partition_count(
    provisional, energy_mev, histories_per_second, memory_limit_bytes, seconds_limit,
  )
  TransportJob::new(
    provisional.name,
    provisional.options,
    partitions,
    provisional.created_at,
  )
}

///|
/// Estimates the maximum in-memory history count for a byte budget.
pub fn histories_for_memory(
  memory_limit_bytes : Int64,
  layers : Int,
  events_per_history : Int,
) -> Int {
  let per_history = estimate_result_memory_bytes(1, layers, events_per_history).max(
    1L,
  )
  if memory_limit_bytes <= 0L {
    0
  } else {
    (memory_limit_bytes / per_history).to_int()
  }
}

///|
/// Returns whether a job can fit in the requested memory envelope.
pub fn job_fits_memory(
  job : TransportJob,
  memory_limit_bytes : Int64,
  events_per_history : Int,
) -> Bool {
  estimate_result_memory_bytes(
    job.options.histories,
    job.options.layers.length(),
    events_per_history,
  ) <=
  memory_limit_bytes
}

///|
/// Creates a deterministic checkpoint schedule from partition boundaries.
pub fn checkpoint_schedule(
  job : TransportJob,
  every_partitions : Int,
) -> Array[Int] {
  let interval = every_partitions.max(1)
  let result = []
  let mut i = interval
  while i < job.partitions.length() {
    result.push(i)
    i = i + interval
  }
  if job.partitions.length() > 0 {
    result.push(job.partitions.length())
  }
  result
}

///|
/// Returns a schedule of cumulative histories for progress reporting.
pub fn history_progress_schedule(job : TransportJob) -> Array[Int] {
  let result = [0]
  let mut total = 0
  let mut i = 0
  while i < job.partitions.length() {
    total = total + job.partitions[i].histories
    result.push(total)
    i = i + 1
  }
  result
}

///|
/// Computes an ETA from completed histories and measured throughput.
pub fn job_eta_seconds(
  job : TransportJob,
  completed_histories : Int,
  histories_per_second : Double,
) -> Double {
  let remaining = (job.requested_histories - completed_histories).max(0)
  if histories_per_second <= 0.0 {
    0.0
  } else {
    remaining.to_double() / histories_per_second
  }
}

///|
/// Returns a normalized progress fraction for a workload.
pub fn job_progress(job : TransportJob, completed_histories : Int) -> Double {
  safe_ratio(
    completed_histories.max(0).min(job.requested_histories).to_double(),
    job.requested_histories.max(1).to_double(),
  )
}

///|
/// Creates a stable resource manifest for a job.
pub fn resource_manifest(
  job : TransportJob,
  energy_mev : Double,
  histories_per_second : Double,
  memory_limit_bytes : Int64,
) -> String {
  "name=" +
  job.name +
  "\nhistories=" +
  job.requested_histories.to_string() +
  "\npartitions=" +
  job.partitions.length().to_string() +
  "\nenergy_mev=" +
  energy_mev.to_string() +
  "\nestimated_seconds=" +
  estimate_job_seconds(job, energy_mev, histories_per_second).to_string() +
  "\nestimated_memory_bytes=" +
  estimate_result_memory_bytes(
    job.options.histories,
    job.options.layers.length(),
    0,
  ).to_string() +
  "\nmemory_limit_bytes=" +
  memory_limit_bytes.to_string()
}

///|
/// Rescales an allocation when a scheduler grants fewer histories.
pub fn rescale_allocation(
  allocation : Array[(Double, Int)],
  histories : Int,
) -> Array[(Double, Int)] {
  let total = allocation.fold(init=0, (sum, item) => sum + item.1.max(0))
  if total <= 0 {
    return allocation.map(item => (item.0, 0))
  }
  let result = []
  let mut assigned = 0
  let mut i = 0
  while i < allocation.length() {
    let count = (allocation[i].1.to_double() *
      histories.max(0).to_double() /
      total.to_double())
      .floor()
      .to_int()
    result.push((allocation[i].0, count))
    assigned = assigned + count
    i = i + 1
  }
  let mut remainder = histories.max(0) - assigned
  i = 0
  while remainder > 0 && result.length() > 0 {
    let (energy, count) = result[i % result.length()]
    result[i % result.length()] = (energy, count + 1)
    remainder = remainder - 1
    i = i + 1
  }
  result
}
