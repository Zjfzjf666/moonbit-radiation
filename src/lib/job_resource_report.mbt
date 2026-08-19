// Job resource reports for schedulers, operators, and CI artifacts.

///|
/// Returns a per-partition memory estimate.
pub fn partition_memory_estimates(
  job : TransportJob,
  events_per_history : Int,
) -> Array[Int64] {
  job.partitions.map(partition => {
    estimate_result_memory_bytes(
      partition.histories,
      job.options.layers.length(),
      events_per_history,
    )
  })
}

///|
/// Returns the maximum partition memory estimate.
pub fn maximum_partition_memory(
  job : TransportJob,
  events_per_history : Int,
) -> Int64 {
  let values = partition_memory_estimates(job, events_per_history)
  if values.length() == 0 {
    0L
  } else {
    values.fold(init=0L, (maximum, value) => maximum.max(value))
  }
}

///|
/// Returns a partition wall-time estimate array.
pub fn partition_time_estimates(
  job : TransportJob,
  histories_per_second : Double,
) -> Array[Double] {
  let throughput = histories_per_second.max(1.0e-12)
  job.partitions.map(partition => partition.histories.to_double() / throughput)
}

///|
/// Returns the maximum partition wall-time estimate.
pub fn maximum_partition_seconds(
  job : TransportJob,
  histories_per_second : Double,
) -> Double {
  array_maximum(partition_time_estimates(job, histories_per_second))
}

///|
/// Creates a resource quality gate.
pub fn resource_budget_gate(
  job : TransportJob,
  memory_limit_bytes : Int64,
  seconds_limit : Double,
  histories_per_second : Double,
  events_per_history : Int,
) -> QualityGate {
  let memory_ok = maximum_partition_memory(job, events_per_history) <=
    memory_limit_bytes
  let time_ok = maximum_partition_seconds(job, histories_per_second) <=
    seconds_limit
  let passed = memory_ok && time_ok
  make_quality_gate(
    "resource-budget",
    passed,
    AuditSeverity::Error,
    "memory_ok=" + memory_ok.to_string() + ",time_ok=" + time_ok.to_string(),
  )
}

///|
/// Returns an operator-readable resource table.
pub fn resource_table(
  job : TransportJob,
  histories_per_second : Double,
  events_per_history : Int,
) -> Array[String] {
  let memory = partition_memory_estimates(job, events_per_history)
  let time = partition_time_estimates(job, histories_per_second)
  let lines = ["partition,histories,memory_bytes,seconds"]
  let mut i = 0
  while i < job.partitions.length() {
    lines.push(
      i.to_string() +
      "," +
      job.partitions[i].histories.to_string() +
      "," +
      memory[i].to_string() +
      "," +
      time[i].to_string(),
    )
    i = i + 1
  }
  lines
}

///|
/// Produces a quality report for a resource envelope.
pub fn resource_quality_report(
  job : TransportJob,
  memory_limit_bytes : Int64,
  seconds_limit : Double,
  histories_per_second : Double,
  events_per_history : Int,
) -> QualityReport {
  let gate = resource_budget_gate(
    job, memory_limit_bytes, seconds_limit, histories_per_second, events_per_history,
  )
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
/// Produces a compact resource report summary.
pub fn resource_report_summary(
  job : TransportJob,
  histories_per_second : Double,
  events_per_history : Int,
) -> String {
  "partitions=" +
  job.partitions.length().to_string() +
  ",maximum_memory_bytes=" +
  maximum_partition_memory(job, events_per_history).to_string() +
  ",maximum_seconds=" +
  maximum_partition_seconds(job, histories_per_second).to_string()
}
