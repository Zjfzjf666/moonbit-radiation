// Numerical methods shared by calibration, field scoring, and optimization.

///|
/// Returns zero for a non-finite value so reports never contain NaN payloads.
pub fn finite_or_zero(value : Double) -> Double {
  if value.is_nan() || value.is_inf() {
    0.0
  } else {
    value
  }
}

///|
/// Clamps a value into an inclusive interval.
pub fn clamp_double(value : Double, lower : Double, upper : Double) -> Double {
  let low = if lower <= upper { lower } else { upper }
  let high = if lower <= upper { upper } else { lower }
  if value < low {
    low
  } else if value > high {
    high
  } else {
    value
  }
}

///|
/// Returns -1, 0, or 1 according to the sign of a value.
pub fn signum_double(value : Double) -> Double {
  if value < 0.0 {
    -1.0
  } else if value > 0.0 {
    1.0
  } else {
    0.0
  }
}

///|
/// Compares floating point values with absolute and relative tolerances.
pub fn nearly_equal(
  first : Double,
  second : Double,
  absolute_tolerance : Double,
  relative_tolerance : Double,
) -> Bool {
  let difference = (first - second).abs()
  difference <=
  absolute_tolerance.abs() +
  relative_tolerance.abs() * first.abs().max(second.abs())
}

///|
/// Evaluates a logarithm only in its valid positive domain.
pub fn safe_ln(value : Double) -> Double {
  if value <= 0.0 || value.is_nan() {
    -1.0e300
  } else {
    @math.ln(value)
  }
}

///|
/// Evaluates an exponential with a bounded argument.
pub fn bounded_exp(value : Double) -> Double {
  @math.exp(clamp_double(value, -700.0, 700.0))
}

///|
/// Builds an evenly spaced grid, including both endpoints when possible.
pub fn uniform_grid(start : Double, end : Double, count : Int) -> Array[Double] {
  if count <= 0 {
    []
  } else if count == 1 {
    [start]
  } else {
    let values = []
    let denominator = (count - 1).to_double()
    let step = (end - start) / denominator
    let mut i = 0
    while i < count {
      values.push(start + i.to_double() * step)
      i = i + 1
    }
    values
  }
}

///|
/// Builds a logarithmically spaced positive grid.
pub fn logarithmic_grid(
  minimum : Double,
  maximum : Double,
  count : Int,
) -> Array[Double] {
  if minimum <= 0.0 || maximum <= 0.0 {
    []
  } else {
    let values = []
    let lower = @math.ln(minimum)
    let upper = @math.ln(maximum)
    let log_values = uniform_grid(lower, upper, count)
    let mut i = 0
    while i < log_values.length() {
      values.push(@math.exp(log_values[i]))
      i = i + 1
    }
    values
  }
}

///|
/// Sums finite entries in an array.
pub fn array_sum(values : Array[Double]) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < values.length() {
    total = total + finite_or_zero(values[i])
    i = i + 1
  }
  total
}

///|
/// Computes an arithmetic mean with an empty-array guard.
pub fn array_mean(values : Array[Double]) -> Double {
  if values.length() == 0 {
    0.0
  } else {
    array_sum(values) / values.length().to_double()
  }
}

///|
/// Computes a weighted mean while ignoring non-positive weights.
pub fn array_weighted_mean(
  values : Array[Double],
  weights : Array[Double],
) -> Double {
  let count = if values.length() < weights.length() {
    values.length()
  } else {
    weights.length()
  }
  let mut weighted = 0.0
  let mut total_weight = 0.0
  let mut i = 0
  while i < count {
    if weights[i] > 0.0 {
      weighted = weighted + values[i] * weights[i]
      total_weight = total_weight + weights[i]
    }
    i = i + 1
  }
  safe_ratio(weighted, total_weight)
}

///|
/// Computes population variance around an optional supplied mean.
pub fn array_variance(values : Array[Double], center : Double) -> Double {
  if values.length() == 0 {
    0.0
  } else {
    let mut total = 0.0
    let mut i = 0
    while i < values.length() {
      let delta = finite_or_zero(values[i]) - center
      total = total + delta * delta
      i = i + 1
    }
    total / values.length().to_double()
  }
}

///|
/// Computes root-mean-square magnitude.
pub fn array_rms(values : Array[Double]) -> Double {
  (array_variance(values, 0.0) + array_mean(values) * array_mean(values)).sqrt()
}

///|
/// Returns the minimum finite value or zero for an empty array.
pub fn array_minimum(values : Array[Double]) -> Double {
  if values.length() == 0 {
    return 0.0
  }
  let mut result = values[0]
  let mut i = 1
  while i < values.length() {
    if values[i] < result {
      result = values[i]
    }
    i = i + 1
  }
  result
}

///|
/// Returns the maximum finite value or zero for an empty array.
pub fn array_maximum(values : Array[Double]) -> Double {
  if values.length() == 0 {
    return 0.0
  }
  let mut result = values[0]
  let mut i = 1
  while i < values.length() {
    if values[i] > result {
      result = values[i]
    }
    i = i + 1
  }
  result
}

///|
/// Computes a prefix sum with the same length as the input.
pub fn cumulative_sum(values : Array[Double]) -> Array[Double] {
  let result = []
  let mut total = 0.0
  let mut i = 0
  while i < values.length() {
    total = total + values[i]
    result.push(total)
    i = i + 1
  }
  result
}

///|
/// Computes first differences for a sampled series.
pub fn first_difference(values : Array[Double]) -> Array[Double] {
  let result = []
  let mut i = 1
  while i < values.length() {
    result.push(values[i] - values[i - 1])
    i = i + 1
  }
  result
}

///|
/// Applies an affine transform to every array entry.
pub fn affine_series(
  values : Array[Double],
  scale : Double,
  offset : Double,
) -> Array[Double] {
  let result = []
  let mut i = 0
  while i < values.length() {
    result.push(values[i] * scale + offset)
    i = i + 1
  }
  result
}

///|
/// Computes a dot product over the common prefix of two arrays.
pub fn array_dot(first : Array[Double], second : Array[Double]) -> Double {
  let count = if first.length() < second.length() {
    first.length()
  } else {
    second.length()
  }
  let mut result = 0.0
  let mut i = 0
  while i < count {
    result = result + first[i] * second[i]
    i = i + 1
  }
  result
}

///|
/// Computes the Euclidean norm of a vector.
pub fn array_norm(values : Array[Double]) -> Double {
  array_dot(values, values).sqrt()
}

///|
/// Normalizes a vector or returns a zero vector for zero norm.
pub fn normalized_array(values : Array[Double]) -> Array[Double] {
  let norm = array_norm(values)
  if norm <= 0.0 {
    Array::make(values.length(), 0.0)
  } else {
    affine_series(values, 1.0 / norm, 0.0)
  }
}

///|
/// Integrates paired samples with the composite trapezoid rule.
pub fn integrate_trapezoid(samples : Array[(Double, Double)]) -> Double {
  if samples.length() < 2 {
    0.0
  } else {
    let mut total = 0.0
    let mut i = 1
    while i < samples.length() {
      let width = samples[i].0 - samples[i - 1].0
      total = total + width * (samples[i].1 + samples[i - 1].1) * 0.5
      i = i + 1
    }
    total
  }
}

///|
/// Integrates equally spaced values with Simpson's rule.
pub fn integrate_simpson(
  start : Double,
  end : Double,
  values : Array[Double],
) -> Double {
  if values.length() < 2 {
    return 0.0
  }
  let intervals = values.length() - 1
  let step = (end - start) / intervals.to_double()
  let mut total = values[0] + values[values.length() - 1]
  let mut i = 1
  while i < values.length() - 1 {
    let coefficient = if i % 2 == 0 { 2.0 } else { 4.0 }
    total = total + coefficient * values[i]
    i = i + 1
  }
  total * step / 3.0
}

///|
/// Integrates a constant-rate segment over a bounded interval.
pub fn integrate_constant(
  rate : Double,
  start : Double,
  end : Double,
) -> Double {
  rate * (end - start).max(0.0)
}

///|
/// Performs linear interpolation between two points.
pub fn linear_interpolate(
  x0 : Double,
  y0 : Double,
  x1 : Double,
  y1 : Double,
  x : Double,
) -> Double {
  if (x1 - x0).abs() <= 1.0e-30 {
    (y0 + y1) * 0.5
  } else {
    y0 + (x - x0) * (y1 - y0) / (x1 - x0)
  }
}

///|
/// Interpolates a sorted paired table with endpoint clamping.
pub fn interpolate_table(
  samples : Array[(Double, Double)],
  x : Double,
) -> Double {
  if samples.length() == 0 {
    return 0.0
  }
  if x <= samples[0].0 {
    return samples[0].1
  }
  let last = samples.length() - 1
  if x >= samples[last].0 {
    return samples[last].1
  }
  let mut i = 1
  while i < samples.length() {
    if x <= samples[i].0 {
      return linear_interpolate(
        samples[i - 1].0,
        samples[i - 1].1,
        samples[i].0,
        samples[i].1,
        x,
      )
    }
    i = i + 1
  }
  samples[last].1
}

///|
/// Returns an interpolated table with a requested output grid.
pub fn resample_table(
  samples : Array[(Double, Double)],
  grid : Array[Double],
) -> Array[(Double, Double)] {
  let result = []
  let mut i = 0
  while i < grid.length() {
    result.push((grid[i], interpolate_table(samples, grid[i])))
    i = i + 1
  }
  result
}

///|
/// Finds a sign-changing bracket in a sampled function table.
pub fn find_sign_bracket(
  samples : Array[(Double, Double)],
) -> (Double, Double)? {
  let mut i = 1
  while i < samples.length() {
    let left = samples[i - 1]
    let right = samples[i]
    if left.1 == 0.0 {
      return Some((left.0, left.0))
    }
    if left.1 * right.1 <= 0.0 {
      return Some((left.0, right.0))
    }
    i = i + 1
  }
  None
}

///|
/// Solves a bracketed scalar root by bisection.
pub fn bisect_root(
  function : (Double) -> Double,
  lower : Double,
  upper : Double,
  tolerance : Double,
  iterations : Int,
) -> Double {
  let mut left = lower
  let mut right = upper
  let mut f_left = function(left)
  let mut i = 0
  while i < iterations && (right - left).abs() > tolerance.abs() {
    let middle = (left + right) * 0.5
    let f_middle = function(middle)
    if f_middle == 0.0 {
      return middle
    }
    if f_left * f_middle <= 0.0 {
      right = middle
    } else {
      left = middle
      f_left = f_middle
    }
    i = i + 1
  }
  (left + right) * 0.5
}

///|
/// Solves a scalar root with a safeguarded secant iteration.
pub fn secant_root(
  function : (Double) -> Double,
  first : Double,
  second : Double,
  tolerance : Double,
  iterations : Int,
) -> Double {
  let mut x0 = first
  let mut x1 = second
  let mut f0 = function(x0)
  let mut f1 = function(x1)
  let mut i = 0
  while i < iterations {
    let denominator = f1 - f0
    if denominator.abs() <= 1.0e-30 {
      return x1
    }
    let x2 = x1 - f1 * (x1 - x0) / denominator
    if (x2 - x1).abs() <= tolerance.abs() {
      return x2
    }
    x0 = x1
    f0 = f1
    x1 = x2
    f1 = function(x1)
    i = i + 1
  }
  x1
}

///|
/// Minimizes a scalar function on an interval with golden-section search.
pub fn golden_section_minimize(
  function : (Double) -> Double,
  lower : Double,
  upper : Double,
  tolerance : Double,
  iterations : Int,
) -> (Double, Double) {
  let ratio = 0.6180339887498949
  let mut left = lower
  let mut right = upper
  let mut x1 = right - ratio * (right - left)
  let mut x2 = left + ratio * (right - left)
  let mut f1 = function(x1)
  let mut f2 = function(x2)
  let mut i = 0
  while i < iterations && (right - left).abs() > tolerance.abs() {
    if f1 > f2 {
      left = x1
      x1 = x2
      f1 = f2
      x2 = left + ratio * (right - left)
      f2 = function(x2)
    } else {
      right = x2
      x2 = x1
      f2 = f1
      x1 = right - ratio * (right - left)
      f1 = function(x1)
    }
    i = i + 1
  }
  let point = (left + right) * 0.5
  (point, function(point))
}

///|
/// Computes the covariance of two equal-length samples.
pub fn covariance(first : Array[Double], second : Array[Double]) -> Double {
  let count = if first.length() < second.length() {
    first.length()
  } else {
    second.length()
  }
  if count == 0 {
    return 0.0
  }
  let first_mean = array_mean(first)
  let second_mean = array_mean(second)
  let mut total = 0.0
  let mut i = 0
  while i < count {
    total = total + (first[i] - first_mean) * (second[i] - second_mean)
    i = i + 1
  }
  total / count.to_double()
}

///|
/// Computes Pearson correlation with a zero-variance guard.
pub fn correlation(first : Array[Double], second : Array[Double]) -> Double {
  let denominator = array_variance(first, array_mean(first)).sqrt() *
    array_variance(second, array_mean(second)).sqrt()
  safe_ratio(covariance(first, second), denominator)
}

///|
/// Fits a constant weighted model to regression points.
pub fn fit_constant(points : Array[RegressionPoint]) -> RegressionModel {
  let values = []
  let weights = []
  let mut i = 0
  while i < points.length() {
    values.push(points[i].y)
    weights.push(if points[i].weight > 0.0 { points[i].weight } else { 1.0 })
    i = i + 1
  }
  let center = array_weighted_mean(values, weights)
  let residuals = []
  i = 0
  while i < values.length() {
    residuals.push(values[i] - center)
    i = i + 1
  }
  let rmse = array_rms(residuals)
  {
    coefficients: [center],
    r_squared: 0.0,
    rmse,
    samples: points.length(),
    valid: points.length() > 0,
  }
}

///|
/// Fits a weighted linear model y = intercept + slope*x.
pub fn fit_linear(points : Array[RegressionPoint]) -> RegressionModel {
  let mut sum_w = 0.0
  let mut sum_x = 0.0
  let mut sum_y = 0.0
  let mut sum_xx = 0.0
  let mut sum_xy = 0.0
  let mut i = 0
  while i < points.length() {
    let point = points[i]
    let weight = if point.weight > 0.0 { point.weight } else { 1.0 }
    sum_w = sum_w + weight
    sum_x = sum_x + weight * point.x
    sum_y = sum_y + weight * point.y
    sum_xx = sum_xx + weight * point.x * point.x
    sum_xy = sum_xy + weight * point.x * point.y
    i = i + 1
  }
  let determinant = sum_w * sum_xx - sum_x * sum_x
  let slope = if determinant.abs() <= 1.0e-30 {
    0.0
  } else {
    (sum_w * sum_xy - sum_x * sum_y) / determinant
  }
  let intercept = if sum_w <= 0.0 {
    0.0
  } else {
    (sum_y - slope * sum_x) / sum_w
  }
  let residuals = regression_residuals(points, [intercept, slope])
  let mean_y = if sum_w <= 0.0 { 0.0 } else { sum_y / sum_w }
  let mut total = 0.0
  let mut unexplained = 0.0
  i = 0
  while i < points.length() {
    let weight = if points[i].weight > 0.0 { points[i].weight } else { 1.0 }
    let centered = points[i].y - mean_y
    total = total + weight * centered * centered
    unexplained = unexplained + weight * residuals[i] * residuals[i]
    i = i + 1
  }
  let r_squared = if total <= 1.0e-30 { 0.0 } else { 1.0 - unexplained / total }
  {
    coefficients: [intercept, slope],
    r_squared,
    rmse: array_rms(residuals),
    samples: points.length(),
    valid: points.length() >= 2 && determinant.abs() > 1.0e-30,
  }
}

///|
/// Fits a quadratic polynomial using three-point interpolation.
pub fn fit_quadratic(points : Array[RegressionPoint]) -> RegressionModel {
  if points.length() < 3 {
    return fit_linear(points)
  }
  let first = points[0]
  let second = points[1]
  let third = points[2]
  let d01 = (first.x - second.x) * (first.x - third.x)
  let d02 = (second.x - first.x) * (second.x - third.x)
  let d03 = (third.x - first.x) * (third.x - second.x)
  let l0 = if d01.abs() <= 1.0e-30 { 0.0 } else { first.y / d01 }
  let l1 = if d02.abs() <= 1.0e-30 { 0.0 } else { second.y / d02 }
  let l2 = if d03.abs() <= 1.0e-30 { 0.0 } else { third.y / d03 }
  let a = l0 + l1 + l2
  let b = -l0 * (second.x + third.x) -
    l1 * (first.x + third.x) -
    l2 * (first.x + second.x)
  let c = l0 * second.x * third.x +
    l1 * first.x * third.x +
    l2 * first.x * second.x
  let residuals = regression_residuals(points, [c, b, a])
  {
    coefficients: [c, b, a],
    r_squared: 0.0,
    rmse: array_rms(residuals),
    samples: points.length(),
    valid: d01.abs() > 1.0e-30 && d02.abs() > 1.0e-30 && d03.abs() > 1.0e-30,
  }
}

///|
/// Evaluates a polynomial coefficient array in ascending power order.
pub fn evaluate_polynomial(coefficients : Array[Double], x : Double) -> Double {
  let mut result = 0.0
  let mut i = coefficients.length()
  while i > 0 {
    i = i - 1
    result = result * x + coefficients[i]
  }
  result
}

///|
/// Evaluates a regression model at one independent value.
pub fn predict_regression(model : RegressionModel, x : Double) -> Double {
  evaluate_polynomial(model.coefficients, x)
}

///|
/// Computes model residuals for the provided points.
pub fn regression_residuals(
  points : Array[RegressionPoint],
  coefficients : Array[Double],
) -> Array[Double] {
  let result = []
  let mut i = 0
  while i < points.length() {
    result.push(points[i].y - evaluate_polynomial(coefficients, points[i].x))
    i = i + 1
  }
  result
}

///|
/// Returns the median of an array using a deterministic selection sort copy.
pub fn array_median(values : Array[Double]) -> Double {
  if values.length() == 0 {
    return 0.0
  }
  let copy = values.copy()
  let mut i = 0
  while i < copy.length() {
    let mut smallest = i
    let mut j = i + 1
    while j < copy.length() {
      if copy[j] < copy[smallest] {
        smallest = j
      }
      j = j + 1
    }
    let temporary = copy[i]
    copy[i] = copy[smallest]
    copy[smallest] = temporary
    i = i + 1
  }
  let middle = copy.length() / 2
  if copy.length() % 2 == 1 {
    copy[middle]
  } else {
    (copy[middle - 1] + copy[middle]) * 0.5
  }
}

///|
/// Returns a quantile using linear interpolation of sorted order statistics.
pub fn array_quantile(values : Array[Double], quantile : Double) -> Double {
  if values.length() == 0 {
    return 0.0
  }
  let copy = values.copy()
  let mut i = 0
  while i < copy.length() {
    let mut smallest = i
    let mut j = i + 1
    while j < copy.length() {
      if copy[j] < copy[smallest] {
        smallest = j
      }
      j = j + 1
    }
    let temporary = copy[i]
    copy[i] = copy[smallest]
    copy[smallest] = temporary
    i = i + 1
  }
  let position = clamp_double(quantile, 0.0, 1.0) *
    (copy.length() - 1).to_double()
  let lower = position.floor().to_int()
  let upper = position.ceil().to_int()
  linear_interpolate(
    lower.to_double(),
    copy[lower],
    upper.to_double(),
    copy[upper],
    position,
  )
}

///|
/// Computes a centered moving average with an edge-clamped window.
pub fn moving_average(values : Array[Double], window : Int) -> Array[Double] {
  if values.length() == 0 {
    return []
  }
  let width = if window <= 0 { 1 } else { window }
  let result = []
  let half = width / 2
  let mut i = 0
  while i < values.length() {
    let left = if i < half { 0 } else { i - half }
    let right = if i + half + 1 > values.length() {
      values.length()
    } else {
      i + half + 1
    }
    let mut total = 0.0
    let mut j = left
    while j < right {
      total = total + values[j]
      j = j + 1
    }
    result.push(total / (right - left).to_double())
    i = i + 1
  }
  result
}

///|
/// Computes a normal probability density.
pub fn normal_pdf(value : Double, mean : Double, sigma : Double) -> Double {
  if sigma <= 0.0 {
    if (value - mean).abs() <= 1.0e-12 {
      1.0
    } else {
      0.0
    }
  } else {
    let z = (value - mean) / sigma
    @math.exp(-0.5 * z * z) / (sigma * 2.5066282746310002)
  }
}

///|
/// Approximates the standard normal CDF without platform-specific FFI.
pub fn normal_cdf(value : Double) -> Double {
  let sign = if value < 0.0 { -1.0 } else { 1.0 }
  let z = value.abs() / 1.4142135623730951
  let t = 1.0 / (1.0 + 0.3275911 * z)
  let polynomial = 1.061405429 * t * t * t * t * t -
    1.453152027 * t * t * t * t +
    1.421413741 * t * t * t -
    0.284496736 * t * t +
    0.254829592 * t
  let erf = 1.0 - polynomial * @math.exp(-z * z)
  0.5 * (1.0 + sign * erf)
}

///|
/// Propagates independent uncertainties through a weighted sum.
pub fn propagate_weighted_uncertainty(
  values : Array[Double],
  uncertainties : Array[Double],
  weights : Array[Double],
) -> Double {
  let count = values.length().min(uncertainties.length()).min(weights.length())
  let mut variance = 0.0
  let mut i = 0
  while i < count {
    let contribution = weights[i] * uncertainties[i]
    variance = variance + contribution * contribution
    i = i + 1
  }
  variance.sqrt()
}

///|
/// Returns true when the tail of a sequence has stabilized.
pub fn sequence_converged(
  values : Array[Double],
  tolerance : Double,
  window : Int,
) -> Bool {
  if values.length() < 2 {
    return false
  }
  let width = if window <= 0 { 1 } else { window }
  if values.length() <= width {
    return false
  }
  let start = values.length() - width
  let reference = values[start]
  let mut i = start + 1
  while i < values.length() {
    if !nearly_equal(values[i], reference, tolerance, tolerance) {
      return false
    }
    i = i + 1
  }
  true
}

///|
/// Creates a two-dimensional identity matrix.
pub fn matrix2_identity() -> Matrix2 {
  { a11: 1.0, a12: 0.0, a21: 0.0, a22: 1.0 }
}

///|
/// Computes a two-dimensional determinant.
pub fn matrix2_determinant(matrix : Matrix2) -> Double {
  matrix.a11 * matrix.a22 - matrix.a12 * matrix.a21
}

///|
/// Computes a two-dimensional inverse when nonsingular.
pub fn matrix2_inverse(matrix : Matrix2) -> Matrix2? {
  let determinant = matrix2_determinant(matrix)
  if determinant.abs() <= 1.0e-30 {
    None
  } else {
    Some({
      a11: matrix.a22 / determinant,
      a12: -matrix.a12 / determinant,
      a21: -matrix.a21 / determinant,
      a22: matrix.a11 / determinant,
    })
  }
}

///|
/// Multiplies a two-dimensional matrix by a pair.
pub fn matrix2_apply(
  matrix : Matrix2,
  x : Double,
  y : Double,
) -> (Double, Double) {
  (matrix.a11 * x + matrix.a12 * y, matrix.a21 * x + matrix.a22 * y)
}

///|
/// Creates a three-dimensional identity matrix.
pub fn matrix3_identity() -> Matrix3 {
  {
    a11: 1.0,
    a12: 0.0,
    a13: 0.0,
    a21: 0.0,
    a22: 1.0,
    a23: 0.0,
    a31: 0.0,
    a32: 0.0,
    a33: 1.0,
  }
}

///|
/// Applies a three-dimensional matrix to a vector.
pub fn matrix3_apply(matrix : Matrix3, vector : Vector3) -> Vector3 {
  Vector3::new(
    matrix.a11 * vector.x + matrix.a12 * vector.y + matrix.a13 * vector.z,
    matrix.a21 * vector.x + matrix.a22 * vector.y + matrix.a23 * vector.z,
    matrix.a31 * vector.x + matrix.a32 * vector.y + matrix.a33 * vector.z,
  )
}

///|
/// Multiplies two three-dimensional matrices.
pub fn matrix3_multiply(first : Matrix3, second : Matrix3) -> Matrix3 {
  {
    a11: first.a11 * second.a11 +
    first.a12 * second.a21 +
    first.a13 * second.a31,
    a12: first.a11 * second.a12 +
    first.a12 * second.a22 +
    first.a13 * second.a32,
    a13: first.a11 * second.a13 +
    first.a12 * second.a23 +
    first.a13 * second.a33,
    a21: first.a21 * second.a11 +
    first.a22 * second.a21 +
    first.a23 * second.a31,
    a22: first.a21 * second.a12 +
    first.a22 * second.a22 +
    first.a23 * second.a32,
    a23: first.a21 * second.a13 +
    first.a22 * second.a23 +
    first.a23 * second.a33,
    a31: first.a31 * second.a11 +
    first.a32 * second.a21 +
    first.a33 * second.a31,
    a32: first.a31 * second.a12 +
    first.a32 * second.a22 +
    first.a33 * second.a32,
    a33: first.a31 * second.a13 +
    first.a32 * second.a23 +
    first.a33 * second.a33,
  }
}

///|
/// Returns the determinant of a three-dimensional matrix.
pub fn matrix3_determinant(matrix : Matrix3) -> Double {
  matrix.a11 * (matrix.a22 * matrix.a33 - matrix.a23 * matrix.a32) -
  matrix.a12 * (matrix.a21 * matrix.a33 - matrix.a23 * matrix.a31) +
  matrix.a13 * (matrix.a21 * matrix.a32 - matrix.a22 * matrix.a31)
}

///|
/// Creates a rotation about the x axis.
pub fn rotation_x(angle : Double) -> Matrix3 {
  let cosine = @math.cos(angle)
  let sine = @math.sin(angle)
  {
    a11: 1.0,
    a12: 0.0,
    a13: 0.0,
    a21: 0.0,
    a22: cosine,
    a23: -sine,
    a31: 0.0,
    a32: sine,
    a33: cosine,
  }
}

///|
/// Creates a rotation about the y axis.
pub fn rotation_y(angle : Double) -> Matrix3 {
  let cosine = @math.cos(angle)
  let sine = @math.sin(angle)
  {
    a11: cosine,
    a12: 0.0,
    a13: sine,
    a21: 0.0,
    a22: 1.0,
    a23: 0.0,
    a31: -sine,
    a32: 0.0,
    a33: cosine,
  }
}

///|
/// Creates a rotation about the z axis.
pub fn rotation_z(angle : Double) -> Matrix3 {
  let cosine = @math.cos(angle)
  let sine = @math.sin(angle)
  {
    a11: cosine,
    a12: -sine,
    a13: 0.0,
    a21: sine,
    a22: cosine,
    a23: 0.0,
    a31: 0.0,
    a32: 0.0,
    a33: 1.0,
  }
}

///|
/// Applies an affine transform to a point.
pub fn transform_point(transform : AffineTransform, point : Vector3) -> Vector3 {
  matrix3_apply(transform.linear, point).add(transform.translation)
}

///|
/// Applies only the linear part of an affine transform to a direction.
pub fn transform_direction(
  transform : AffineTransform,
  direction : Vector3,
) -> Vector3 {
  matrix3_apply(transform.linear, direction)
}
