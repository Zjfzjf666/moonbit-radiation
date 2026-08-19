// Calibration and response-fitting primitives for measured shielding data.

///|
/// Creates a weighted regression point with a safe default weight.
pub fn calibration_point(
  x : Double,
  y : Double,
  weight : Double,
  label : String,
) -> RegressionPoint {
  {
    x,
    y,
    weight: if weight.is_nan() || weight <= 0.0 {
      1.0
    } else {
      weight
    },
    label,
  }
}

///|
/// Converts paired energies and observations into calibration points.
pub fn make_calibration_points(
  energies : Array[Double],
  observations : Array[Double],
  uncertainties : Array[Double],
) -> Array[RegressionPoint] {
  let count = energies.length().min(observations.length())
  let result = []
  let mut i = 0
  while i < count {
    let uncertainty = if i < uncertainties.length() {
      uncertainties[i].abs()
    } else {
      0.0
    }
    let weight = if uncertainty > 0.0 {
      1.0 / (uncertainty * uncertainty)
    } else {
      1.0
    }
    result.push(
      calibration_point(
        energies[i],
        observations[i],
        weight,
        "sample-" + i.to_string(),
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Predicts the response of a calibrated regression curve.
pub fn calibrated_response(
  model : RegressionModel,
  energy_mev : Double,
) -> Double {
  predict_regression(model, energy_mev.max(0.0))
}

///|
/// Returns relative residuals with a stable zero-observation convention.
pub fn relative_calibration_residuals(
  points : Array[RegressionPoint],
  model : RegressionModel,
) -> Array[Double] {
  let result = []
  let mut i = 0
  while i < points.length() {
    let observed = points[i].y
    let residual = observed - calibrated_response(model, points[i].x)
    result.push(
      if observed.abs() <= 1.0e-30 {
        residual.abs()
      } else {
        residual / observed
      },
    )
    i = i + 1
  }
  result
}

///|
/// Returns the largest absolute relative error in a calibration set.
pub fn maximum_relative_calibration_error(
  points : Array[RegressionPoint],
  model : RegressionModel,
) -> Double {
  let errors = relative_calibration_residuals(points, model)
  array_maximum(errors.map(value => value.abs()))
}

///|
/// Fits a linear scale and offset to measured response values.
pub fn fit_response_curve(
  points : Array[RegressionPoint],
  quadratic : Bool,
) -> RegressionModel {
  if quadratic {
    fit_quadratic(points)
  } else {
    fit_linear(points)
  }
}

///|
/// Fits a positive attenuation scale against a reference material table.
pub fn fit_attenuation_scale(
  material : Material,
  energies : Array[Double],
  observed_mu : Array[Double],
  uncertainties : Array[Double],
) -> CalibrationResult {
  let points = []
  let count = energies.length().min(observed_mu.length())
  let mut i = 0
  while i < count {
    let predicted = material.get_total_mu(energies[i])
    let observation = observed_mu[i]
    let uncertainty = if i < uncertainties.length() {
      uncertainties[i].abs()
    } else {
      0.0
    }
    let weight = if uncertainty > 0.0 {
      1.0 / (uncertainty * uncertainty)
    } else {
      1.0
    }
    points.push(
      calibration_point(predicted, observation, weight, "mu-" + i.to_string()),
    )
    i = i + 1
  }
  let model = fit_linear(points)
  let scale = if model.coefficients.length() > 1 {
    model.coefficients[1]
  } else {
    1.0
  }
  let safe_scale = if scale.is_nan() || scale <= 0.0 { 1.0 } else { scale }
  let residuals = relative_calibration_residuals(points, model)
  let maximum = array_maximum(residuals.map(value => value.abs()))
  {
    material_name: material.name,
    scale_factor: safe_scale,
    model,
    residuals,
    maximum_relative_error: maximum,
    accepted: model.valid && maximum <= 0.05,
  }
}

///|
/// Applies a calibration scale to a material table while preserving provenance in its name.
pub fn apply_attenuation_calibration(
  material : Material,
  result : CalibrationResult,
) -> Material {
  material.scaled(material.name + " [calibrated]", result.scale_factor)
}

///|
/// Computes a response curve for one material and a logarithmic energy grid.
pub fn material_response_curve(
  material : Material,
  minimum_energy : Double,
  maximum_energy : Double,
  samples : Int,
) -> Array[RegressionPoint] {
  let energies = logarithmic_grid(minimum_energy, maximum_energy, samples)
  let result = []
  let mut i = 0
  while i < energies.length() {
    let value = material.get_total_mu(energies[i])
    result.push(
      calibration_point(energies[i], value, 1.0, "material-" + i.to_string()),
    )
    i = i + 1
  }
  result
}

///|
/// Computes a calibrated transmission curve through a homogeneous slab.
pub fn material_transmission_curve(
  material : Material,
  thickness_cm : Double,
  minimum_energy : Double,
  maximum_energy : Double,
  samples : Int,
) -> Array[RegressionPoint] {
  let energies = logarithmic_grid(minimum_energy, maximum_energy, samples)
  let result = []
  let thickness = thickness_cm.max(0.0)
  let mut i = 0
  while i < energies.length() {
    let transmission = @math.exp(
      -material.get_total_mu(energies[i]) * thickness,
    )
    result.push(
      calibration_point(
        energies[i],
        transmission,
        1.0,
        "transmission-" + i.to_string(),
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Calculates a detector energy scale from channel and line pairs.
pub fn fit_detector_energy_scale(
  channels : Array[Double],
  energies_mev : Array[Double],
  uncertainties : Array[Double],
) -> CalibrationResult {
  let points = make_calibration_points(channels, energies_mev, uncertainties)
  let model = fit_linear(points)
  let residuals = relative_calibration_residuals(points, model)
  let maximum = array_maximum(residuals.map(value => value.abs()))
  {
    material_name: "detector-energy-scale",
    scale_factor: if model.coefficients.length() > 1 {
      model.coefficients[1]
    } else {
      0.0
    },
    model,
    residuals,
    maximum_relative_error: maximum,
    accepted: model.valid && maximum <= 0.02,
  }
}

///|
/// Converts a detector channel to energy with a fitted calibration.
pub fn detector_channel_energy(
  result : CalibrationResult,
  channel : Double,
) -> Double {
  calibrated_response(result.model, channel)
}

///|
/// Returns channel residuals in the original measurement units.
pub fn detector_calibration_residuals(
  result : CalibrationResult,
  channels : Array[Double],
  energies_mev : Array[Double],
) -> Array[Double] {
  let count = channels.length().min(energies_mev.length())
  let residuals = []
  let mut i = 0
  while i < count {
    residuals.push(
      energies_mev[i] - detector_channel_energy(result, channels[i]),
    )
    i = i + 1
  }
  residuals
}

///|
/// Estimates a two-sided normal interval for a predicted response.
pub fn calibration_prediction_interval(
  model : RegressionModel,
  residuals : Array[Double],
  energy_mev : Double,
  confidence_multiplier : Double,
) -> (Double, Double) {
  let uncertainty = array_rms(residuals) * confidence_multiplier.abs()
  let center = calibrated_response(model, energy_mev)
  (center - uncertainty, center + uncertainty)
}

///|
/// Computes a weighted goodness-of-fit score from a calibration set.
pub fn calibration_goodness_of_fit(
  points : Array[RegressionPoint],
  model : RegressionModel,
) -> Double {
  if points.length() == 0 || !model.valid {
    0.0
  } else {
    model.r_squared.max(0.0).min(1.0)
  }
}

///|
/// Rejects a calibration when it is outside physical response bounds.
pub fn calibration_is_physical(
  points : Array[RegressionPoint],
  model : RegressionModel,
  lower_bound : Double,
  upper_bound : Double,
) -> Bool {
  if !model.valid {
    return false
  }
  let low = lower_bound.min(upper_bound)
  let high = lower_bound.max(upper_bound)
  let mut valid = true
  let mut i = 0
  while i < points.length() && valid {
    let prediction = calibrated_response(model, points[i].x)
    valid = prediction >= low &&
      prediction <= high &&
      !prediction.is_nan() &&
      !prediction.is_inf()
    i = i + 1
  }
  valid
}

///|
/// Builds a complete material calibration diagnostic.
pub fn material_calibration_report(
  material : Material,
  energies : Array[Double],
  observed_mu : Array[Double],
  uncertainties : Array[Double],
  tolerance : Double,
) -> CalibrationResult {
  let result = fit_attenuation_scale(
    material, energies, observed_mu, uncertainties,
  )
  {
    ..result,
    accepted: result.accepted &&
    result.maximum_relative_error <= tolerance.abs(),
  }
}

///|
/// Computes a leave-one-out style stability score for a calibration curve.
pub fn calibration_stability_score(points : Array[RegressionPoint]) -> Double {
  if points.length() < 3 {
    return 0.0
  }
  let mut total = 0.0
  let mut used = 0
  let mut i = 0
  while i < points.length() {
    let reduced = []
    let mut j = 0
    while j < points.length() {
      if i != j {
        reduced.push(points[j])
      }
      j = j + 1
    }
    let model = fit_linear(reduced)
    if model.valid {
      total = total + maximum_relative_calibration_error([points[i]], model)
      used = used + 1
    }
    i = i + 1
  }
  if used == 0 {
    0.0
  } else {
    1.0 / (1.0 + total / used.to_double())
  }
}

///|
/// Returns a compact calibration summary for reports and logs.
pub fn calibration_summary(result : CalibrationResult) -> String {
  "material=" +
  result.material_name +
  ",scale=" +
  result.scale_factor.to_string() +
  ",rmse=" +
  result.model.rmse.to_string() +
  ",r2=" +
  result.model.r_squared.to_string() +
  ",max_relative_error=" +
  result.maximum_relative_error.to_string() +
  ",accepted=" +
  result.accepted.to_string()
}
