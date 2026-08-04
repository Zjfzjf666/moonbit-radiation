// Analytical radiation shielding models and physical equations

///|
/// Computes the exponential attenuation I = I0 * exp(-mu * x).
pub fn exponential_attenuation(i0 : Double, mu : Double, x : Double) -> Double {
  i0 * @math.exp(-mu * x)
}

///|
/// Computes the Half-Value Layer (HVL) thickness: ln(2) / mu.
pub fn half_value_layer(mu : Double) -> Double {
  if mu > 0.0 {
    0.6931471805599453 / mu
  } else {
    0.0
  }
}

///|
/// Computes the Tenth-Value Layer (TVL) thickness: ln(10) / mu.
pub fn tenth_value_layer(mu : Double) -> Double {
  if mu > 0.0 {
    2.302585092994046 / mu
  } else {
    0.0
  }
}

///|
/// Helper function to interpolate Taylor buildup factor parameters for key materials.
fn get_taylor_params(
  material_name : String,
  energy : Double,
) -> (Double, Double, Double) {
  // Pre-tabulated Taylor buildup factor parameters at [0.5, 1.0, 2.0, 5.0] MeV
  let lead_a = [2.0, 2.45, 2.50, 2.10]
  let lead_a1 = [-0.04, -0.054, -0.045, -0.035]
  let lead_a2 = [0.08, 0.015, 0.010, 0.005]

  let iron_a = [7.5, 8.13, 6.20, 4.20]
  let iron_a1 = [-0.08, -0.088, -0.075, -0.060]
  let iron_a2 = [0.05, 0.018, 0.012, 0.008]

  let conc_a = [12.0, 10.3, 7.80, 4.80]
  let conc_a1 = [-0.10, -0.095, -0.080, -0.065]
  let conc_a2 = [0.06, 0.020, 0.015, 0.010]

  let water_a = [17.0, 14.2, 9.80, 5.80]
  let water_a1 = [-0.11, -0.103, -0.088, -0.070]
  let water_a2 = [0.07, 0.022, 0.016, 0.011]

  let lower = material_name.to_lower()
  let (a_arr, a1_arr, a2_arr) = if lower == "lead" || lower == "pb" {
    (lead_a, lead_a1, lead_a2)
  } else if lower == "iron" || lower == "fe" {
    (iron_a, iron_a1, iron_a2)
  } else if lower == "water" || lower == "h2o" {
    (water_a, water_a1, water_a2)
  } else {
    (conc_a, conc_a1, conc_a2) // Default to Concrete / Air
  }

  let grid = [0.5, 1.0, 2.0, 5.0]
  let n = 4
  let e = if energy < 0.5 { 0.5 } else if energy > 5.0 { 5.0 } else { energy }

  let mut idx = 0
  let mut i = 0
  while i < n - 1 {
    if e >= grid[i] && e <= grid[i + 1] {
      idx = i
      break
    }
    i = i + 1
  }

  let t = (e - grid[idx]) / (grid[idx + 1] - grid[idx])
  let a = (1.0 - t) * a_arr[idx] + t * a_arr[idx + 1]
  let a1 = (1.0 - t) * a1_arr[idx] + t * a1_arr[idx + 1]
  let a2 = (1.0 - t) * a2_arr[idx] + t * a2_arr[idx + 1]
  (a, a1, a2)
}

///|
/// Computes Taylor buildup factor B(E, mu*x) = A * exp(-a1 * mu*x) + (1 - A) * exp(-a2 * mu*x).
pub fn buildup_factor_taylor(
  energy : Double,
  mu_x : Double,
  material_name : String,
) -> Double {
  if mu_x <= 0.0 {
    return 1.0
  }
  let (a, a1, a2) = get_taylor_params(material_name, energy)
  a * @math.exp(-a1 * mu_x) + (1.0 - a) * @math.exp(-a2 * mu_x)
}

///|
/// Computes multi-layer attenuation with buildup factors combined using Broder's formula.
pub fn multi_layer_attenuation(
  i0 : Double,
  layers : Array[ShieldingLayer],
  energy : Double,
) -> Double {
  let n = layers.length()
  if n == 0 {
    return i0
  }

  let mut total_optical_path = 0.0
  let mut i = 0
  while i < n {
    let layer = layers[i]
    let mu = layer.material.get_total_mu(energy)
    total_optical_path = total_optical_path + mu * layer.thickness
    i = i + 1
  }

  let mut buildup = 1.0
  if n > 0 {
    let layer1 = layers[0]
    let mu1 = layer1.material.get_total_mu(energy)
    let x1 = layer1.thickness
    buildup = buildup_factor_taylor(energy, mu1 * x1, layer1.material.name)

    let mut sum_mu_x = mu1 * x1
    let mut j = 1
    while j < n {
      let layer_j = layers[j]
      let mu_j = layer_j.material.get_total_mu(energy)
      let x_j = layer_j.thickness

      let b_current = buildup_factor_taylor(
        energy,
        sum_mu_x + mu_j * x_j,
        layer_j.material.name,
      )
      let b_prev = buildup_factor_taylor(
        energy,
        sum_mu_x,
        layer_j.material.name,
      )
      buildup = buildup + b_current - b_prev

      sum_mu_x = sum_mu_x + mu_j * x_j
      j = j + 1
    }
  }

  i0 * buildup * @math.exp(-total_optical_path)
}
