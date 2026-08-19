// Numerical workflow adapters for production scans and acceptance curves.

///|
/// Creates a weighted scan over a scalar parameter.
pub fn parameter_scan(
  minimum : Double,
  maximum : Double,
  samples : Int,
  evaluator : (Double) -> Double,
) -> Array[RegressionPoint] {
  let grid = uniform_grid(minimum, maximum, samples)
  let result = []
  let mut i = 0
  while i < grid.length() {
    result.push(
      calibration_point(
        grid[i],
        evaluator(grid[i]),
        1.0,
        "scan-" + i.to_string(),
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Computes an integral over a scalar evaluator.
pub fn integrate_evaluator(
  minimum : Double,
  maximum : Double,
  samples : Int,
  evaluator : (Double) -> Double,
) -> Double {
  let grid = uniform_grid(minimum, maximum, samples)
  let points = []
  let mut i = 0
  while i < grid.length() {
    points.push((grid[i], evaluator(grid[i])))
    i = i + 1
  }
  integrate_trapezoid(points)
}

///|
/// Locates the maximum value of a scalar evaluator on a grid.
pub fn maximize_evaluator(
  minimum : Double,
  maximum : Double,
  samples : Int,
  evaluator : (Double) -> Double,
) -> (Double, Double) {
  let grid = uniform_grid(minimum, maximum, samples)
  if grid.length() == 0 {
    return (minimum, evaluator(minimum))
  }
  let mut best_x = grid[0]
  let mut best_y = evaluator(best_x)
  let mut i = 1
  while i < grid.length() {
    let value = evaluator(grid[i])
    if value > best_y {
      best_y = value
      best_x = grid[i]
    }
    i = i + 1
  }
  (best_x, best_y)
}

///|
/// Locates the minimum value of a scalar evaluator on a grid.
pub fn minimize_evaluator(
  minimum : Double,
  maximum : Double,
  samples : Int,
  evaluator : (Double) -> Double,
) -> (Double, Double) {
  let grid = uniform_grid(minimum, maximum, samples)
  if grid.length() == 0 {
    return (minimum, evaluator(minimum))
  }
  let mut best_x = grid[0]
  let mut best_y = evaluator(best_x)
  let mut i = 1
  while i < grid.length() {
    let value = evaluator(grid[i])
    if value < best_y {
      best_y = value
      best_x = grid[i]
    }
    i = i + 1
  }
  (best_x, best_y)
}

///|
/// Computes a finite-difference derivative scan.
pub fn derivative_scan(
  minimum : Double,
  maximum : Double,
  samples : Int,
  evaluator : (Double) -> Double,
  relative_step : Double,
) -> Array[RegressionPoint] {
  let grid = uniform_grid(minimum, maximum, samples)
  let result = []
  let mut i = 0
  while i < grid.length() {
    let step = grid[i].abs().max(1.0e-6) * relative_step.abs().max(1.0e-8)
    let derivative = safe_ratio(
      evaluator(grid[i] + step) - evaluator((grid[i] - step).max(1.0e-12)),
      2.0 * step,
    )
    result.push(
      calibration_point(grid[i], derivative, 1.0, "derivative-" + i.to_string()),
    )
    i = i + 1
  }
  result
}

///|
/// Returns the maximum absolute value in a regression point array.
pub fn point_response_maximum(points : Array[RegressionPoint]) -> Double {
  array_maximum(points.map(point => point.y.abs()))
}

///|
/// Returns a normalized response curve.
pub fn normalize_response_curve(
  points : Array[RegressionPoint],
) -> Array[RegressionPoint] {
  let maximum = point_response_maximum(points).max(1.0e-30)
  points.map(point => { ..point, y: point.y / maximum })
}

///|
/// Computes the area under a regression response curve.
pub fn response_curve_area(points : Array[RegressionPoint]) -> Double {
  let pairs = points.map(point => (point.x, point.y))
  integrate_trapezoid(pairs)
}

///|
/// Computes a curve acceptance gate against a maximum residual.
pub fn curve_acceptance_gate(
  points : Array[RegressionPoint],
  model : RegressionModel,
  tolerance : Double,
) -> QualityGate {
  let residuals = regression_residuals(points, model.coefficients)
  let maximum = array_maximum(residuals.map(value => value.abs()))
  let passed = model.valid && maximum <= tolerance.abs()
  make_quality_gate(
    "curve-fit",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "maximum_residual=" + maximum.to_string(),
  )
}

///|
/// Produces a compact scan summary.
pub fn numerical_scan_summary(points : Array[RegressionPoint]) -> String {
  "samples=" +
  points.length().to_string() +
  ",area=" +
  response_curve_area(points).to_string() +
  ",maximum=" +
  point_response_maximum(points).to_string()
}
