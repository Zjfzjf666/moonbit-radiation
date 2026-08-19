// Depth-dose and field-profile calculations.

///|
/// Converts a uniform z mesh into a dose-rate profile for one material.
pub fn dose_profile_from_mesh(
  mesh : Mesh1D,
  material : Material,
  source_rate_per_second : Double,
  beam_area_cm2 : Double,
  histories : Int,
) -> DepthDoseProfile {
  let profile = mesh.profile()
  let points = []
  let mut integral = 0.0
  let mut peak_depth = 0.0
  let mut peak_dose = 0.0
  let density = if material.density <= 0.0 { 1.0 } else { material.density }
  let area = if beam_area_cm2 <= 0.0 { 1.0 } else { beam_area_cm2 }
  let history_scale = if histories <= 0 { 1.0 } else { histories.to_double() }
  let mut i = 0
  while i < profile.length() {
    let deposited = profile[i].1 / history_scale
    let mass = area * mesh.cell_width * density
    let dose = dose_rate_from_deposition(
      deposited, source_rate_per_second, mass,
    )
    let point = DepthDosePoint::{
      depth_cm: profile[i].0,
      deposited_mev_per_history: deposited,
      dose_gy_per_hour: dose,
    }
    points.push(point)
    integral = integral + dose * mesh.cell_width
    if dose > peak_dose {
      peak_dose = dose
      peak_depth = profile[i].0
    }
    i = i + 1
  }
  {
    points,
    integral_dose_gy_per_hour: integral,
    peak_depth_cm: peak_depth,
    peak_dose_gy_per_hour: peak_dose,
  }
}

///|
/// Builds a depth-dose profile from per-layer energy deposition.
pub fn layer_depth_dose_profile(
  result : TransportResult,
  layers : Array[ShieldingLayer],
  source_rate_per_second : Double,
  beam_area_cm2 : Double,
) -> DepthDoseProfile {
  let points = []
  let mut depth = 0.0
  let mut integral = 0.0
  let mut peak_depth = 0.0
  let mut peak_dose = 0.0
  let mut i = 0
  while i < layers.length() {
    let layer = layers[i]
    let deposition = match result.energy_deposition.get(i) {
      Some(value) => value
      None => 0.0
    }
    let mass = layer_mass_grams(layer, beam_area_cm2)
    let dose = dose_rate_from_deposition(
      deposition, source_rate_per_second, mass,
    )
    let center = depth + layer.thickness * 0.5
    points.push(DepthDosePoint::{
      depth_cm: center,
      deposited_mev_per_history: deposition,
      dose_gy_per_hour: dose,
    })
    integral = integral + dose * layer.thickness
    if dose > peak_dose {
      peak_dose = dose
      peak_depth = center
    }
    depth = depth + layer.thickness
    i = i + 1
  }
  {
    points,
    integral_dose_gy_per_hour: integral,
    peak_depth_cm: peak_depth,
    peak_dose_gy_per_hour: peak_dose,
  }
}

///|
/// Computes the analytical absorbed energy profile of a homogeneous slab.
pub fn analytical_absorbed_profile(
  material : Material,
  energy : Double,
  thickness : Double,
  cells : Int,
  incident_fluence : Double,
) -> Array[(Double, Double)] {
  let count = if cells <= 0 { 1 } else { cells }
  let width = if thickness > 0.0 { thickness / count.to_double() } else { 0.0 }
  let result = []
  let mut i = 0
  while i < count {
    let start = i.to_double() * width
    let end = start + width
    let incoming = incident_fluence *
      @math.exp(-material.get_total_mu(energy) * start)
    let outgoing = incident_fluence *
      @math.exp(-material.get_total_mu(energy) * end)
    result.push(((start + end) * 0.5, incoming - outgoing))
    i = i + 1
  }
  result
}

///|
/// Returns the depth at which an analytical profile reaches a target fraction.
pub fn depth_for_transmission(
  material : Material,
  energy : Double,
  target : Double,
) -> Double {
  required_material_thickness(material, energy, target)
}

///|
/// Returns the peak point in a depth-dose profile.
pub fn DepthDoseProfile::peak(self : DepthDoseProfile) -> DepthDosePoint? {
  if self.points.length() == 0 {
    None
  } else {
    let mut result = self.points[0]
    let mut i = 1
    while i < self.points.length() {
      if self.points[i].dose_gy_per_hour > result.dose_gy_per_hour {
        result = self.points[i]
      }
      i = i + 1
    }
    Some(result)
  }
}
