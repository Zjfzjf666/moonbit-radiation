// Time-domain analysis for activity, dose, and detector response schedules.

///|
/// Returns a copy of time points ordered by increasing time.
pub fn sort_time_points(points : Array[TimeDosePoint]) -> Array[TimeDosePoint] {
  let remaining = points.copy()
  let result = []
  while remaining.length() > 0 {
    let mut best = 0
    let mut time = remaining[0].time_seconds
    let mut i = 1
    while i < remaining.length() {
      if remaining[i].time_seconds < time {
        best = i
        time = remaining[i].time_seconds
      }
      i = i + 1
    }
    result.push(remaining[best])
    let _ = remaining.remove(best)
  }
  result
}

///|
/// Interpolates a time series while retaining uncertainty by linear blending.
pub fn interpolate_time_series(
  series : TimeDoseSeries,
  time_seconds : Double,
) -> TimeDosePoint {
  if series.points.length() == 0 {
    return { time_seconds, value: 0.0, uncertainty: 0.0 }
  }
  if time_seconds <= series.points[0].time_seconds {
    return series.points[0]
  }
  let last = series.points[series.points.length() - 1]
  if time_seconds >= last.time_seconds {
    return last
  }
  let mut i = 1
  while i < series.points.length() {
    let right = series.points[i]
    if time_seconds <= right.time_seconds {
      let left = series.points[i - 1]
      let fraction = safe_ratio(
        time_seconds - left.time_seconds,
        right.time_seconds - left.time_seconds,
      )
      return {
        time_seconds,
        value: left.value + fraction * (right.value - left.value),
        uncertainty: left.uncertainty +
        fraction * (right.uncertainty - left.uncertainty),
      }
    }
    i = i + 1
  }
  last
}

///|
/// Resamples a series on an evenly spaced time grid.
pub fn resample_time_series(
  series : TimeDoseSeries,
  start_seconds : Double,
  end_seconds : Double,
  samples : Int,
) -> Array[TimeDosePoint] {
  let count = samples.max(1)
  let start = start_seconds.min(end_seconds)
  let end = start_seconds.max(end_seconds)
  let result = []
  let mut i = 0
  while i < count {
    let fraction = if count == 1 {
      0.0
    } else {
      i.to_double() / (count - 1).to_double()
    }
    result.push(
      interpolate_time_series(series, start + fraction * (end - start)),
    )
    i = i + 1
  }
  result
}

///|
/// Computes a finite-difference derivative of a time series.
pub fn time_series_derivative(
  points : Array[TimeDosePoint],
) -> Array[TimeDosePoint] {
  let sorted = sort_time_points(points)
  let result = []
  let mut i = 0
  while i < sorted.length() {
    let derivative = if sorted.length() <= 1 {
      0.0
    } else if i == 0 {
      safe_ratio(
        sorted[1].value - sorted[0].value,
        sorted[1].time_seconds - sorted[0].time_seconds,
      )
    } else if i == sorted.length() - 1 {
      safe_ratio(
        sorted[i].value - sorted[i - 1].value,
        sorted[i].time_seconds - sorted[i - 1].time_seconds,
      )
    } else {
      safe_ratio(
        sorted[i + 1].value - sorted[i - 1].value,
        sorted[i + 1].time_seconds - sorted[i - 1].time_seconds,
      )
    }
    result.push({
      time_seconds: sorted[i].time_seconds,
      value: derivative,
      uncertainty: 0.0,
    })
    i = i + 1
  }
  result
}

///|
/// Integrates arbitrary time points using a trapezoidal rule.
pub fn integrate_time_points(points : Array[TimeDosePoint]) -> Double {
  let sorted = sort_time_points(points)
  let pairs = []
  let mut i = 1
  while i < sorted.length() {
    if i == 1 {
      pairs.push((sorted[0].time_seconds, sorted[0].value))
    }
    pairs.push((sorted[i].time_seconds, sorted[i].value))
    i = i + 1
  }
  integrate_trapezoid(pairs)
}

///|
/// Computes the integral of a time series over a closed window.
pub fn integrate_time_window(
  series : TimeDoseSeries,
  window : TimeWindow,
) -> Double {
  let points = resample_time_series(
    series,
    window.start_seconds,
    window.end_seconds,
    32,
  )
  integrate_time_points(points)
}

///|
/// Finds the maximum point in a time series.
pub fn time_series_peak(points : Array[TimeDosePoint]) -> TimeDosePoint {
  if points.length() == 0 {
    return { time_seconds: 0.0, value: 0.0, uncertainty: 0.0 }
  }
  let mut best = points[0]
  let mut i = 1
  while i < points.length() {
    if points[i].value > best.value {
      best = points[i]
    }
    i = i + 1
  }
  best
}

///|
/// Finds the first crossing of a value threshold.
pub fn time_series_threshold_crossing(
  points : Array[TimeDosePoint],
  threshold : Double,
) -> Double? {
  let sorted = sort_time_points(points)
  let mut i = 1
  while i < sorted.length() {
    let left = sorted[i - 1]
    let right = sorted[i]
    if left.value < threshold && right.value >= threshold {
      let fraction = safe_ratio(
        threshold - left.value,
        right.value - left.value,
      )
      return Some(
        left.time_seconds + fraction * (right.time_seconds - left.time_seconds),
      )
    }
    i = i + 1
  }
  None
}

///|
/// Adds two time series by evaluating both on a shared grid.
pub fn add_time_series(
  first : TimeDoseSeries,
  second : TimeDoseSeries,
  samples : Int,
) -> TimeDoseSeries {
  let start = if first.points.length() == 0 {
    0.0
  } else {
    first.points[0].time_seconds
  }
  let second_start = if second.points.length() == 0 {
    0.0
  } else {
    second.points[0].time_seconds
  }
  let end = if first.points.length() == 0 {
    second.points[second.points.length() - 1].time_seconds
  } else {
    first.points[first.points.length() - 1].time_seconds
  }
  let second_end = if second.points.length() == 0 {
    0.0
  } else {
    second.points[second.points.length() - 1].time_seconds
  }
  let start_time = start.min(second_start)
  let end_time = end.max(second_end)
  let first_grid = resample_time_series(first, start_time, end_time, samples)
  let second_grid = resample_time_series(second, start_time, end_time, samples)
  let points = []
  let mut i = 0
  while i < first_grid.length().min(second_grid.length()) {
    points.push({
      time_seconds: first_grid[i].time_seconds,
      value: first_grid[i].value + second_grid[i].value,
      uncertainty: first_grid[i].uncertainty + second_grid[i].uncertainty,
    })
    i = i + 1
  }
  make_time_dose_series(points)
}

///|
/// Scales the value and uncertainty of a time series.
pub fn scale_time_series(
  series : TimeDoseSeries,
  factor : Double,
) -> TimeDoseSeries {
  let points = series.points.map(point => {
    ..point,
    value: point.value * factor,
    uncertainty: point.uncertainty * factor.abs(),
  })
  make_time_dose_series(points)
}

///|
/// Shifts a time series in time without changing its values.
pub fn shift_time_series(
  series : TimeDoseSeries,
  shift_seconds : Double,
) -> TimeDoseSeries {
  let points = series.points.map(point => {
    ..point,
    time_seconds: point.time_seconds + shift_seconds,
  })
  make_time_dose_series(points)
}

///|
/// Applies an exponential decay response to a source time series.
pub fn decay_time_series(
  series : TimeDoseSeries,
  decay_constant : Double,
) -> TimeDoseSeries {
  let points = series.points.map(point => {
    ..point,
    value: point.value *
    @math.exp(-decay_constant.max(0.0) * point.time_seconds),
  })
  make_time_dose_series(points)
}

///|
/// Computes a cumulative integral series for online dose display.
pub fn cumulative_time_series(points : Array[TimeDosePoint]) -> TimeDoseSeries {
  let sorted = sort_time_points(points)
  let result = []
  let mut total = 0.0
  let mut i = 0
  while i < sorted.length() {
    if i > 0 {
      total = total +
        0.5 *
        (sorted[i].value + sorted[i - 1].value) *
        (sorted[i].time_seconds - sorted[i - 1].time_seconds).max(0.0)
    }
    result.push({ ..sorted[i], value: total })
    i = i + 1
  }
  make_time_dose_series(result)
}

///|
/// Computes a moving average on an irregular time series after resampling.
pub fn smooth_time_series(
  series : TimeDoseSeries,
  samples : Int,
  window : Int,
) -> TimeDoseSeries {
  if series.points.length() == 0 {
    return make_time_dose_series([])
  }
  let grid = resample_time_series(
    series,
    series.points[0].time_seconds,
    series.points[series.points.length() - 1].time_seconds,
    samples,
  )
  let values = moving_average(grid.map(point => point.value), window)
  let points = []
  let mut i = 0
  while i < grid.length() {
    points.push({ ..grid[i], value: values[i] })
    i = i + 1
  }
  make_time_dose_series(points)
}

///|
/// Returns a compact time-series diagnostic string.
pub fn time_series_summary(series : TimeDoseSeries) -> String {
  "samples=" +
  series.points.length().to_string() +
  ",integral=" +
  series.integral.to_string() +
  ",peak=" +
  series.peak.to_string() +
  ",peak_time=" +
  series.peak_time_seconds.to_string()
}
