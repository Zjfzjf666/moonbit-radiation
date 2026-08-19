// Material-table utilities for custom mixtures and reproducibility checks.

///|
/// Returns the mass attenuation coefficient of a material.
pub fn Material::mass_attenuation(self : Material, energy : Double) -> Double {
  if self.density <= 0.0 {
    0.0
  } else {
    self.get_total_mu(energy) / self.density
  }
}

///|
/// Returns the mass coefficient for one explicit channel.
pub fn Material::mass_channel(
  self : Material,
  energy : Double,
  interaction : InteractionType,
) -> Double {
  let value = match interaction {
    InteractionType::Photoelectric => self.get_photoelectric_mu(energy)
    InteractionType::Compton => self.get_compton_mu(energy)
    InteractionType::PairProduction => self.get_pair_prod_mu(energy)
    _ => 0.0
  }
  if self.density <= 0.0 {
    0.0
  } else {
    value / self.density
  }
}

///|
/// Returns the lower and upper energy limits represented by a material table.
pub fn Material::energy_range(self : Material) -> EnergyInterval {
  if self.energy_grid.length() == 0 {
    EnergyInterval::{ lower: 0.0, upper: 0.0 }
  } else {
    EnergyInterval::{
      lower: self.energy_grid[0],
      upper: self.energy_grid[self.energy_grid.length() - 1],
    }
  }
}

///|
/// Returns a deterministic checksum-like sum for table regression tests.
pub fn Material::table_checksum(self : Material) -> Double {
  let mut checksum = self.density
  let mut i = 0
  while i < self.energy_grid.length() {
    checksum = checksum + self.energy_grid[i] * 0.1
    checksum = checksum + self.mass_atten_total[i]
    checksum = checksum + self.mass_photoelectric[i] * 0.01
    checksum = checksum + self.mass_compton[i] * 0.001
    checksum = checksum + self.mass_pair_prod[i] * 0.0001
    i = i + 1
  }
  checksum
}

///|
/// Scales all tabulated mass coefficients while retaining the table grid.
pub fn Material::scaled(
  self : Material,
  name : String,
  scale : Double,
) -> Material {
  let factor = if scale < 0.0 { 0.0 } else { scale }
  let total = []
  let photo = []
  let compton = []
  let pair = []
  let mut i = 0
  while i < self.energy_grid.length() {
    total.push(self.mass_atten_total[i] * factor)
    photo.push(self.mass_photoelectric[i] * factor)
    compton.push(self.mass_compton[i] * factor)
    pair.push(self.mass_pair_prod[i] * factor)
    i = i + 1
  }
  Material::{
    name,
    density: self.density,
    energy_grid: self.energy_grid,
    mass_atten_total: total,
    mass_photoelectric: photo,
    mass_compton: compton,
    mass_pair_prod: pair,
  }
}

///|
/// Creates a weighted mixture using a common tabulated energy grid.
pub fn mix_materials(
  materials : Array[Material],
  fractions : Array[Double],
  name : String,
  density : Double,
) -> Material {
  if materials.length() == 0 {
    return Material::air()
  }
  let count = if materials.length() < fractions.length() {
    materials.length()
  } else {
    fractions.length()
  }
  let weights = Array::make(count, 0.0)
  let mut sum = 0.0
  let mut i = 0
  while i < count {
    weights[i] = if fractions[i] < 0.0 { 0.0 } else { fractions[i] }
    sum = sum + weights[i]
    i = i + 1
  }
  let grid = materials[0].energy_grid
  let total = Array::make(grid.length(), 0.0)
  let photo = Array::make(grid.length(), 0.0)
  let compton = Array::make(grid.length(), 0.0)
  let pair = Array::make(grid.length(), 0.0)
  if sum > 0.0 {
    i = 0
    while i < count {
      let weight = weights[i] / sum
      let material = materials[i]
      let limit = if grid.length() < material.energy_grid.length() {
        grid.length()
      } else {
        material.energy_grid.length()
      }
      let mut j = 0
      while j < limit {
        total[j] = total[j] + material.mass_atten_total[j] * weight
        photo[j] = photo[j] + material.mass_photoelectric[j] * weight
        compton[j] = compton[j] + material.mass_compton[j] * weight
        pair[j] = pair[j] + material.mass_pair_prod[j] * weight
        j = j + 1
      }
      i = i + 1
    }
  }
  Material::{
    name,
    density: if density > 0.0 {
      density
    } else {
      1.0
    },
    energy_grid: grid,
    mass_atten_total: total,
    mass_photoelectric: photo,
    mass_compton: compton,
    mass_pair_prod: pair,
  }
}

///|
/// Returns the materials ranked by linear attenuation at an energy.
pub fn rank_materials(
  materials : Array[Material],
  energy : Double,
) -> Array[(String, Double)] {
  let result = []
  let mut i = 0
  while i < materials.length() {
    result.push((materials[i].name, materials[i].get_total_mu(energy)))
    i = i + 1
  }
  let mut j = 0
  while j < result.length() {
    let mut k = j + 1
    while k < result.length() {
      if result[k].1 > result[j].1 {
        let temporary = result[j]
        result[j] = result[k]
        result[k] = temporary
      }
      k = k + 1
    }
    j = j + 1
  }
  result
}
