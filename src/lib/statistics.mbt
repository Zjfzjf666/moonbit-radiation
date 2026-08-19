// Numerically stable statistics, confidence intervals, and histograms.

///|
/// Creates an empty accumulator.
pub fn OnlineStatistics::new() -> OnlineStatistics {
  { samples: 0, sum: 0.0, sum_squares: 0.0, minimum: 0.0, maximum: 0.0 }
}

///|
/// Adds a finite value to an accumulator.
pub fn OnlineStatistics::add(self : OnlineStatistics, value : Double) -> Unit {
  if value.is_nan() || value.is_inf() {
    return
  }
  if self.samples == 0 {
    self.minimum = value
    self.maximum = value
  } else {
    if value < self.minimum {
      self.minimum = value
    }
    if value > self.maximum {
      self.maximum = value
    }
  }
  self.samples = self.samples + 1
  self.sum = self.sum + value
  self.sum_squares = self.sum_squares + value * value
}

///|
/// Adds all values from an array.
pub fn OnlineStatistics::add_array(
  self : OnlineStatistics,
  values : Array[Double],
) -> Unit {
  let mut i = 0
  while i < values.length() {
    self.add(values[i])
    i = i + 1
  }
}

///|
/// Merges another accumulator into this one.
pub fn OnlineStatistics::merge(
  self : OnlineStatistics,
  other : OnlineStatistics,
) -> Unit {
  if other.samples == 0 {
    return
  }
  if self.samples == 0 {
    self.minimum = other.minimum
    self.maximum = other.maximum
  } else {
    if other.minimum < self.minimum {
      self.minimum = other.minimum
    }
    if other.maximum > self.maximum {
      self.maximum = other.maximum
    }
  }
  self.samples = self.samples + other.samples
  self.sum = self.sum + other.sum
  self.sum_squares = self.sum_squares + other.sum_squares
}

///|
/// Returns the sample count.
pub fn OnlineStatistics::count(self : OnlineStatistics) -> Int {
  self.samples
}

///|
/// Returns the arithmetic mean, or zero for an empty sample.
pub fn OnlineStatistics::mean(self : OnlineStatistics) -> Double {
  if self.samples == 0 {
    0.0
  } else {
    self.sum / self.samples.to_double()
  }
}

///|
/// Returns the unbiased sample variance.
pub fn OnlineStatistics::variance(self : OnlineStatistics) -> Double {
  if self.samples < 2 {
    return 0.0
  }
  let n = self.samples.to_double()
  let value = (self.sum_squares - self.sum * self.sum / n) / (n - 1.0)
  if value < 0.0 && value > -1.0e-12 {
    0.0
  } else {
    value
  }
}

///|
/// Returns the sample standard deviation.
pub fn OnlineStatistics::standard_deviation(self : OnlineStatistics) -> Double {
  self.variance().sqrt()
}

///|
/// Returns the standard error of the mean.
pub fn OnlineStatistics::standard_error(self : OnlineStatistics) -> Double {
  if self.samples == 0 {
    0.0
  } else {
    self.standard_deviation() / self.samples.to_double().sqrt()
  }
}

///|
/// Returns a 95 percent normal-approximation confidence interval.
pub fn OnlineStatistics::confidence_interval(
  self : OnlineStatistics,
) -> ConfidenceInterval {
  let mean = self.mean()
  let error = self.standard_error()
  {
    mean,
    standard_error: error,
    lower_95: mean - 1.959963984540054 * error,
    upper_95: mean + 1.959963984540054 * error,
    samples: self.samples,
  }
}

///|
/// Returns the minimum or zero for an empty sample.
pub fn OnlineStatistics::min(self : OnlineStatistics) -> Double {
  if self.samples == 0 {
    0.0
  } else {
    self.minimum
  }
}

///|
/// Returns the maximum or zero for an empty sample.
pub fn OnlineStatistics::max(self : OnlineStatistics) -> Double {
  if self.samples == 0 {
    0.0
  } else {
    self.maximum
  }
}

///|
/// Computes statistics for an array in one call.
pub fn statistics_of(values : Array[Double]) -> OnlineStatistics {
  let result = OnlineStatistics::new()
  result.add_array(values)
  result
}

///|
/// Computes a confidence interval from independent batch means.
pub fn confidence_from_batches(
  batch_means : Array[Double],
) -> ConfidenceInterval {
  let stats = statistics_of(batch_means)
  let batch_error = stats.standard_error()
  let n = batch_means.length()
  {
    mean: stats.mean(),
    standard_error: batch_error,
    lower_95: stats.mean() - 1.959963984540054 * batch_error,
    upper_95: stats.mean() + 1.959963984540054 * batch_error,
    samples: n,
  }
}

///|
/// Creates a fixed-width histogram.
pub fn Histogram::new(lower : Double, upper : Double, bins : Int) -> Histogram {
  let count = if bins <= 0 { 1 } else { bins }
  let lo = if lower.is_nan() { 0.0 } else { lower }
  let hi = if upper > lo { upper } else { lo + 1.0 }
  {
    lower: lo,
    upper: hi,
    bin_width: (hi - lo) / count.to_double(),
    counts: Array::make(count, 0),
    underflow: 0,
    overflow: 0,
  }
}

///|
/// Adds one value to a histogram.
pub fn Histogram::add(self : Histogram, value : Double) -> Unit {
  if value < self.lower {
    self.underflow = self.underflow + 1
    return
  }
  if value >= self.upper {
    self.overflow = self.overflow + 1
    return
  }
  let raw = ((value - self.lower) / self.bin_width).floor().to_int()
  let index = if raw < 0 {
    0
  } else if raw >= self.counts.length() {
    self.counts.length() - 1
  } else {
    raw
  }
  self.counts[index] = self.counts[index] + 1
}

///|
/// Adds an array of observations to a histogram.
pub fn Histogram::add_array(self : Histogram, values : Array[Double]) -> Unit {
  let mut i = 0
  while i < values.length() {
    self.add(values[i])
    i = i + 1
  }
}

///|
/// Returns the number of in-range bins.
pub fn Histogram::bins(self : Histogram) -> Int {
  self.counts.length()
}

///|
/// Returns a bin count by index.
pub fn Histogram::count_at(self : Histogram, index : Int) -> Int {
  match self.counts.get(index) {
    Some(value) => value
    None => 0
  }
}

///|
/// Returns the center coordinate of a bin.
pub fn Histogram::center_at(self : Histogram, index : Int) -> Double {
  self.lower + (index.to_double() + 0.5) * self.bin_width
}

///|
/// Returns the total observations including under/overflow.
pub fn Histogram::total(self : Histogram) -> Int {
  let mut total = self.underflow + self.overflow
  let mut i = 0
  while i < self.counts.length() {
    total = total + self.counts[i]
    i = i + 1
  }
  total
}

///|
/// Returns the in-range probability at a bin.
pub fn Histogram::probability_at(self : Histogram, index : Int) -> Double {
  let total = self.total()
  if total == 0 {
    0.0
  } else {
    self.count_at(index).to_double() / total.to_double()
  }
}

///|
/// Returns the largest in-range bin and its count.
pub fn Histogram::mode(self : Histogram) -> (Int, Int) {
  let mut index = -1
  let mut value = 0
  let mut i = 0
  while i < self.counts.length() {
    if self.counts[i] > value {
      value = self.counts[i]
      index = i
    }
    i = i + 1
  }
  (index, value)
}

///|
/// Clamps a probability-like value into the closed unit interval.
pub fn clamp_probability(value : Double) -> Double {
  if value.is_nan() || value < 0.0 {
    0.0
  } else if value > 1.0 {
    1.0
  } else {
    value
  }
}

///|
/// Computes a ratio without producing infinity for a zero denominator.
pub fn safe_ratio(numerator : Double, denominator : Double) -> Double {
  if denominator.abs() <= 1.0e-30 {
    0.0
  } else {
    numerator / denominator
  }
}
