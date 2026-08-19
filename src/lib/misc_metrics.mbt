// Small stable metrics used by final reports.

///|
/// Returns a safe ratio metric.
pub fn metric_ratio(first : Double, second : Double) -> Double {
  safe_ratio(first, second)
}

///|
/// Returns a clamped metric.
pub fn metric_probability(value : Double) -> Double {
  clamp_probability(value)
}

///|
/// Returns a non-negative metric.
pub fn metric_nonnegative(value : Double) -> Double {
  physical_dose(value)
}

///|
/// Returns a metric interval width.
pub fn metric_interval_width(lower : Double, upper : Double) -> Double {
  (upper - lower).abs()
}

///|
/// Returns a metric midpoint.
pub fn metric_midpoint(lower : Double, upper : Double) -> Double {
  (lower + upper) * 0.5
}

///|
/// Returns a metric margin.
pub fn metric_margin(observed : Double, limit : Double) -> Double {
  limit - observed
}

///|
/// Returns a metric pass flag.
pub fn metric_pass(observed : Double, limit : Double) -> Bool {
  observed <= limit
}

///|
/// Returns a metric status.
pub fn metric_status(observed : Double, limit : Double) -> String {
  if metric_pass(observed, limit) {
    "pass"
  } else {
    "fail"
  }
}

///|
/// Returns a compact metric record.
pub fn metric_record(
  name : String,
  observed : Double,
  limit : Double,
) -> String {
  name +
  ",observed=" +
  observed.to_string() +
  ",limit=" +
  limit.to_string() +
  ",status=" +
  metric_status(observed, limit)
}

///|
/// Returns a finite-safe metric.
pub fn metric_finite(value : Double) -> Double {
  if value.is_nan() || value.is_inf() {
    0.0
  } else {
    value
  }
}

///|
/// Returns a lower-bounded metric.
pub fn metric_floor(value : Double, lower : Double) -> Double {
  metric_finite(value).max(lower)
}

///|
/// Returns an upper-bounded metric.
pub fn metric_ceiling(value : Double, upper : Double) -> Double {
  metric_finite(value).min(upper)
}

///|
/// Returns a metric with both bounds applied.
pub fn metric_clamp(value : Double, lower : Double, upper : Double) -> Double {
  metric_ceiling(metric_floor(value, lower.min(upper)), lower.max(upper))
}

///|
/// Returns a relative metric difference.
pub fn metric_relative_difference(first : Double, second : Double) -> Double {
  safe_ratio(first - second, first.abs().max(1.0e-30))
}

///|
/// Returns a weighted metric.
pub fn metric_weighted(value : Double, weight : Double) -> Double {
  value * weight.max(0.0)
}

///|
/// Returns a metric summary line.
pub fn metric_summary_line(name : String, value : Double) -> String {
  name + "=" + metric_finite(value).to_string()
}

///|
/// Returns a boolean metric as text.
pub fn metric_bool_line(name : String, value : Bool) -> String {
  name + "=" + value.to_string()
}

///|
/// Returns an integer metric as text.
pub fn metric_int_line(name : String, value : Int) -> String {
  name + "=" + value.to_string()
}

///|
/// Returns a metric in percentage units.
pub fn metric_percent(value : Double) -> Double {
  metric_probability(value) * 100.0
}

///|
/// Returns a metric in parts per million.
pub fn metric_ppm(value : Double) -> Double {
  metric_probability(value) * 1.0e6
}

///|
/// Returns a positive metric logarithm.
pub fn metric_log(value : Double) -> Double {
  @math.ln(metric_finite(value).max(1.0e-300))
}

///|
/// Returns a metric exponential.
pub fn metric_exp(value : Double) -> Double {
  @math.exp(metric_finite(value).min(700.0))
}

///|
/// Returns the smaller metric.
pub fn metric_min(first : Double, second : Double) -> Double {
  first.min(second)
}

///|
/// Returns the larger metric.
pub fn metric_max(first : Double, second : Double) -> Double {
  first.max(second)
}

///|
/// Returns the average of two metrics.
pub fn metric_average(first : Double, second : Double) -> Double {
  (first + second) * 0.5
}

///|
/// Returns the RMS of two metrics.
pub fn metric_rms_pair(first : Double, second : Double) -> Double {
  (first * first + second * second).sqrt() * 0.7071067811865476
}

///|
/// Returns a metric tolerance check.
pub fn metric_near(first : Double, second : Double, tolerance : Double) -> Bool {
  (first - second).abs() <= tolerance.abs()
}

///|
/// Returns a metric ordering check.
pub fn metric_ordered(lower : Double, upper : Double) -> Bool {
  upper >= lower
}

///|
/// Returns a metric sign.
pub fn metric_sign(value : Double) -> Int {
  if value < 0.0 {
    -1
  } else if value > 0.0 {
    1
  } else {
    0
  }
}

///|
/// Returns an absolute metric.
pub fn metric_abs(value : Double) -> Double {
  value.abs()
}

///|
/// Returns a squared metric.
pub fn metric_square(value : Double) -> Double {
  value * value
}

///|
/// Returns a metric cube.
pub fn metric_cube(value : Double) -> Double {
  value * value * value
}

///|
/// Returns a metric validity flag.
pub fn metric_valid(value : Double) -> Bool {
  !value.is_nan() && !value.is_inf()
}

///|
/// Returns a metric zero flag.
pub fn metric_is_zero(value : Double) -> Bool {
  value == 0.0
}

///|
/// Returns a metric positive flag.
pub fn metric_is_positive(value : Double) -> Bool {
  value > 0.0
}

///|
/// Returns a metric negative flag.
pub fn metric_is_negative(value : Double) -> Bool {
  value < 0.0
}

///|
/// Returns a metric unit conversion to percent.
pub fn metric_to_percent(value : Double) -> Double {
  value * 100.0
}

///|
/// Returns a metric unit conversion from percent.
pub fn metric_from_percent(value : Double) -> Double {
  value / 100.0
}

///|
/// Returns a metric unit conversion to kilo units.
pub fn metric_to_kilo(value : Double) -> Double {
  value / 1000.0
}

///|
/// Returns a metric unit conversion to mega units.
pub fn metric_to_mega(value : Double) -> Double {
  value / 1.0e6
}
