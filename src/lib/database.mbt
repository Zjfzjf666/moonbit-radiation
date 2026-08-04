// Material database and log-linear cross-section interpolation

///|
/// Helper function to perform log-linear interpolation for cross-sections.
/// Falling back to linear interpolation if any boundary value is zero (like pair production).
fn interpolate(
  grid : Array[Double],
  vals : Array[Double],
  e : Double,
) -> Double {
  let n = grid.length()
  if e <= grid[0] {
    return vals[0]
  }
  if e >= grid[n - 1] {
    return vals[n - 1]
  }
  // Find energy interval
  let mut idx = 0
  let mut i = 0
  while i < n - 1 {
    if e >= grid[i] && e <= grid[i + 1] {
      idx = i
      break
    }
    i = i + 1
  }
  let e0 = grid[idx]
  let e1 = grid[idx + 1]
  let v0 = vals[idx]
  let v1 = vals[idx + 1]

  if v0 > 0.0 && v1 > 0.0 {
    let log_e = @math.ln(e)
    let log_e0 = @math.ln(e0)
    let log_e1 = @math.ln(e1)
    let t = (log_e - log_e0) / (log_e1 - log_e0)
    @math.exp((1.0 - t) * @math.ln(v0) + t * @math.ln(v1))
  } else {
    let t = (e - e0) / (e1 - e0)
    (1.0 - t) * v0 + t * v1
  }
}

// Standard Energy Grid (MeV)

///|
fn get_standard_energy_grid() -> Array[Double] {
  [0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0]
}

///|
/// Predefined Lead (Pb) material. Density = 11.34 g/cm^3.
pub fn Material::lead() -> Material {
  Material::{
    name: "Lead",
    density: 11.34,
    energy_grid: get_standard_energy_grid(),
    mass_atten_total: [
      131.0, 8.04, 5.55, 0.999, 0.151, 0.0710, 0.0456, 0.0427, 0.0494,
    ],
    mass_photoelectric: [
      130.0, 7.50, 5.10, 0.700, 0.050, 0.0055, 0.0000, 0.0000, 0.0000,
    ],
    mass_compton: [
      1.0, 0.54, 0.45, 0.299, 0.101, 0.0655, 0.0436, 0.0227, 0.0124,
    ],
    mass_pair_prod: [
      0.0, 0.00, 0.00, 0.000, 0.000, 0.0000, 0.0020, 0.0200, 0.0370,
    ],
  }
}

///|
/// Predefined Iron (Fe) material. Density = 7.87 g/cm^3.
pub fn Material::iron() -> Material {
  Material::{
    name: "Iron",
    density: 7.87,
    energy_grid: get_standard_energy_grid(),
    mass_atten_total: [
      171.0, 1.95, 0.372, 0.146, 0.0841, 0.0599, 0.0425, 0.0333, 0.0300,
    ],
    mass_photoelectric: [
      170.0, 1.60, 0.200, 0.023, 0.0020, 0.0003, 0.0000, 0.0000, 0.0000,
    ],
    mass_compton: [
      1.0, 0.35, 0.172, 0.123, 0.0821, 0.0596, 0.0416, 0.0287, 0.0185,
    ],
    mass_pair_prod: [
      0.0, 0.00, 0.000, 0.000, 0.0000, 0.0000, 0.0009, 0.0046, 0.0115,
    ],
  }
}

///|
/// Predefined Concrete material. Density = 2.3 g/cm^3.
pub fn Material::concrete() -> Material {
  Material::{
    name: "Concrete",
    density: 2.3,
    energy_grid: get_standard_energy_grid(),
    mass_atten_total: [
      26.2, 0.366, 0.170, 0.124, 0.0870, 0.0635, 0.0445, 0.0305, 0.0229,
    ],
    mass_photoelectric: [
      25.5, 0.180, 0.020, 0.002, 0.0001, 0.0000, 0.0000, 0.0000, 0.0000,
    ],
    mass_compton: [
      0.7, 0.186, 0.150, 0.122, 0.0869, 0.0635, 0.0443, 0.0290, 0.0180,
    ],
    mass_pair_prod: [
      0.0, 0.000, 0.000, 0.000, 0.0000, 0.0000, 0.0002, 0.0015, 0.0049,
    ],
  }
}

///|
/// Predefined Water (H2O) material. Density = 1.0 g/cm^3.
pub fn Material::water() -> Material {
  Material::{
    name: "Water",
    density: 1.0,
    energy_grid: get_standard_energy_grid(),
    mass_atten_total: [
      4.88, 0.226, 0.171, 0.137, 0.0967, 0.0706, 0.0493, 0.0302, 0.0221,
    ],
    mass_photoelectric: [
      4.70, 0.040, 0.003, 0.000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000,
    ],
    mass_compton: [
      0.18, 0.186, 0.168, 0.137, 0.0967, 0.0706, 0.0492, 0.0294, 0.0202,
    ],
    mass_pair_prod: [
      0.00, 0.000, 0.000, 0.000, 0.0000, 0.0000, 0.0001, 0.0008, 0.0019,
    ],
  }
}

///|
/// Predefined Air material. Density = 0.001205 g/cm^3.
pub fn Material::air() -> Material {
  Material::{
    name: "Air",
    density: 0.001205,
    energy_grid: get_standard_energy_grid(),
    mass_atten_total: [
      4.67, 0.208, 0.154, 0.123, 0.0871, 0.0636, 0.0445, 0.0272, 0.0195,
    ],
    mass_photoelectric: [
      4.50, 0.032, 0.002, 0.000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000,
    ],
    mass_compton: [
      0.17, 0.176, 0.152, 0.123, 0.0871, 0.0636, 0.0444, 0.0267, 0.0180,
    ],
    mass_pair_prod: [
      0.00, 0.000, 0.000, 0.000, 0.0000, 0.0000, 0.0001, 0.0005, 0.0015,
    ],
  }
}

///|
/// Lookup a material by name (case-insensitive).
pub fn Material::find_by_name(name : String) -> Material? {
  let lower = name.to_lower()
  if lower == "lead" || lower == "pb" {
    Some(Material::lead())
  } else if lower == "iron" || lower == "fe" {
    Some(Material::iron())
  } else if lower == "concrete" {
    Some(Material::concrete())
  } else if lower == "water" || lower == "h2o" {
    Some(Material::water())
  } else if lower == "air" {
    Some(Material::air())
  } else {
    None
  }
}

///|
/// Computes the total linear attenuation coefficient mu (cm^-1).
pub fn Material::get_total_mu(self : Material, energy : Double) -> Double {
  interpolate(self.energy_grid, self.mass_atten_total, energy) * self.density
}

///|
/// Computes the linear cross-section for photoelectric effect (cm^-1).
pub fn Material::get_photoelectric_mu(
  self : Material,
  energy : Double,
) -> Double {
  interpolate(self.energy_grid, self.mass_photoelectric, energy) * self.density
}

///|
/// Computes the linear cross-section for Compton scattering (cm^-1).
pub fn Material::get_compton_mu(self : Material, energy : Double) -> Double {
  interpolate(self.energy_grid, self.mass_compton, energy) * self.density
}

///|
/// Computes the linear cross-section for pair production (cm^-1).
pub fn Material::get_pair_prod_mu(self : Material, energy : Double) -> Double {
  interpolate(self.energy_grid, self.mass_pair_prod, energy) * self.density
}

///|
test "Interpolation logic" {
  let grid = [0.1, 1.0, 10.0]
  let vals = [100.0, 10.0, 1.0]

  assert_true((interpolate(grid, vals, 0.1) - 100.0).abs() <= 1.0e-7)
  assert_true((interpolate(grid, vals, 1.0) - 10.0).abs() <= 1.0e-7)
  assert_true((interpolate(grid, vals, 10.0) - 1.0).abs() <= 1.0e-7)

  assert_true(
    (interpolate(grid, vals, 0.316227766) - 31.6227766).abs() <= 1.0e-3,
  )

  let grid_zero = [1.0, 2.0]
  let vals_zero = [0.0, 10.0]
  assert_true((interpolate(grid_zero, vals_zero, 1.5) - 5.0).abs() <= 1.0e-7)
}
