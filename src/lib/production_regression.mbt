// Regression fixtures and trend diagnostics for production outputs.

///|
/// Creates a regression curve from paired scan coordinates.
pub fn regression_curve(
  xs : Array[Double],
  ys : Array[Double],
  label : String,
) -> Array[RegressionPoint] {
  let count = xs.length().min(ys.length())
  let result = []
  let mut i = 0
  while i < count {
    result.push(
      calibration_point(xs[i], ys[i], 1.0, label + "-" + i.to_string()),
    )
    i = i + 1
  }
  result
}

///|
/// Fits a production trend to an output curve.
pub fn fit_production_trend(
  points : Array[RegressionPoint],
  quadratic : Bool,
) -> RegressionModel {
  fit_response_curve(points, quadratic)
}

///|
/// Returns the relative trend slope of a fitted model.
pub fn trend_slope(model : RegressionModel) -> Double {
  if model.coefficients.length() < 2 {
    0.0
  } else {
    model.coefficients[1]
  }
}

///|
/// Returns the predicted output range over a scan interval.
pub fn trend_prediction_range(
  model : RegressionModel,
  minimum : Double,
  maximum : Double,
  samples : Int,
) -> (Double, Double) {
  let grid = uniform_grid(minimum, maximum, samples)
  let values = grid.map(x => predict_regression(model, x))
  (array_minimum(values), array_maximum(values))
}

///|
/// Computes a residual distribution summary.
pub fn residual_summary(
  points : Array[RegressionPoint],
  model : RegressionModel,
) -> (Double, Double, Double) {
  let residuals = regression_residuals(points, model.coefficients)
  (
    array_mean(residuals),
    array_rms(residuals),
    array_maximum(residuals.map(value => value.abs())),
  )
}

///|
/// Returns a quality gate from regression diagnostics.
pub fn regression_quality_gate(
  points : Array[RegressionPoint],
  model : RegressionModel,
  rmse_limit : Double,
  relative_error_limit : Double,
) -> QualityGate {
  let (_, rmse, maximum) = residual_summary(points, model)
  let passed = model.valid &&
    rmse <= rmse_limit.abs() &&
    maximum <= relative_error_limit.abs()
  make_quality_gate(
    "regression",
    passed,
    if passed {
      AuditSeverity::Info
    } else {
      AuditSeverity::Error
    },
    "rmse=" + rmse.to_string() + ",maximum=" + maximum.to_string(),
  )
}

///|
/// Computes a monotonicity score for ordered regression points.
pub fn curve_monotonicity(
  points : Array[RegressionPoint],
  increasing : Bool,
) -> Double {
  if points.length() < 2 {
    return 1.0
  }
  let mut good = 0
  let mut i = 1
  while i < points.length() {
    let valid = if increasing {
      points[i].y >= points[i - 1].y
    } else {
      points[i].y <= points[i - 1].y
    }
    if valid {
      good = good + 1
    }
    i = i + 1
  }
  good.to_double() / (points.length() - 1).to_double()
}

///|
/// Computes an exponential attenuation trend and its residuals.
pub fn attenuation_trend(
  material : Material,
  energies : Array[Double],
  thickness_cm : Double,
) -> RegressionModel {
  let points = []
  let mut i = 0
  while i < energies.length() {
    let value = @math.ln(
      @math.exp(-material.get_total_mu(energies[i]) * thickness_cm.max(0.0)).max(
        1.0e-300,
      ),
    )
    points.push(
      calibration_point(energies[i], value, 1.0, "attenuation-" + i.to_string()),
    )
    i = i + 1
  }
  fit_linear(points)
}

///|
/// Returns a bootstrap-like deterministic block estimate of a mean.
pub fn block_means(values : Array[Double], block_size : Int) -> Array[Double] {
  let width = block_size.max(1)
  let result = []
  let mut start = 0
  while start < values.length() {
    let end = (start + width).min(values.length())
    let block = []
    let mut i = start
    while i < end {
      block.push(values[i])
      i = i + 1
    }
    result.push(array_mean(block))
    start = end
  }
  result
}

///|
/// Computes a confidence interval from deterministic block means.
pub fn block_mean_interval(
  values : Array[Double],
  block_size : Int,
) -> ConfidenceInterval {
  confidence_from_batches(block_means(values, block_size))
}

///|
/// Returns a compact regression diagnostics summary.
pub fn regression_diagnostics_summary(
  points : Array[RegressionPoint],
  model : RegressionModel,
) -> String {
  let (mean, rmse, maximum) = residual_summary(points, model)
  "samples=" +
  points.length().to_string() +
  ",r_squared=" +
  model.r_squared.to_string() +
  ",mean_residual=" +
  mean.to_string() +
  ",rmse=" +
  rmse.to_string() +
  ",maximum_residual=" +
  maximum.to_string()
}
