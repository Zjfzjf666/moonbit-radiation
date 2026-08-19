// Engineering calculations built on transport and material primitives.

///|
/// Returns the mass of one slab layer under a rectangular beam footprint.
pub fn layer_mass_grams(
  layer : ShieldingLayer,
  beam_area_cm2 : Double,
) -> Double {
  if beam_area_cm2 <= 0.0 || layer.thickness <= 0.0 {
    0.0
  } else {
    beam_area_cm2 * layer.thickness * layer.material.density
  }
}

///|
/// Converts deposited energy per history into dose rate in Gy/hour.
pub fn dose_rate_from_deposition(
  deposited_mev_per_history : Double,
  source_rate_per_second : Double,
  mass_grams : Double,
) -> Double {
  if mass_grams <= 0.0 || source_rate_per_second < 0.0 {
    return 0.0
  }
  deposited_mev_per_history *
  source_rate_per_second *
  3600.0 *
  mev_to_joule *
  1000.0 /
  mass_grams
}

///|
/// Builds a layer-by-layer dosimetry report from a transport result.
pub fn make_dose_report(
  result : TransportResult,
  layers : Array[ShieldingLayer],
  source_rate_per_second : Double,
  beam_area_cm2 : Double,
) -> DoseReport {
  let reports = []
  let mut total = 0.0
  let mut i = 0
  while i < layers.length() {
    let deposition = match result.energy_deposition.get(i) {
      Some(value) => value
      None => 0.0
    }
    let mass = layer_mass_grams(layers[i], beam_area_cm2)
    let rate = dose_rate_from_deposition(
      deposition, source_rate_per_second, mass,
    )
    reports.push(LayerDose::{
      layer_index: i,
      material_name: layers[i].material.name,
      deposited_energy_mev_per_history: deposition,
      mass_grams: mass,
      dose_gy_per_history: if mass <= 0.0 {
        0.0
      } else {
        deposition * mev_to_joule * 1000.0 / mass
      },
      dose_rate_gy_per_hour: rate,
    })
    total = total + rate
    i = i + 1
  }
  {
    source_rate_per_second,
    beam_area_cm2,
    layers: reports,
    total_dose_gy_per_hour: total,
  }
}

///|
/// Returns a rough photon dose coefficient in Gy cm^2 per MeV history.
pub fn photon_dose_coefficient(material : Material, energy : Double) -> Double {
  let mu_en = approximate_mass_energy_absorption(material, energy)
  mu_en * mev_to_joule * 1000.0
}

///|
/// Estimates absorbed energy per incident photon using attenuation and a
/// mass-energy absorption coefficient.
pub fn absorbed_energy_fluence(
  material : Material,
  energy : Double,
  thickness : Double,
  incident_fluence : Double,
) -> Double {
  let transmission = @math.exp(-material.get_total_mu(energy) * thickness)
  let absorbed = if transmission > 1.0 { 0.0 } else { 1.0 - transmission }
  incident_fluence * energy * absorbed
}

///|
/// Evaluates one candidate design with narrow-beam physics.
pub fn evaluate_design(
  layers : Array[ShieldingLayer],
  energy : Double,
  target_transmission : Double,
) -> ShieldingDesign {
  let stack = LayerStack::from_layers(layers)
  let transmission = stack.analytic_transmission(energy)
  {
    layers,
    total_thickness: stack.thickness(),
    optical_depth: stack.optical_depth(energy),
    transmission,
    meets_target: transmission <= target_transmission,
  }
}

///|
/// Searches a single material from zero to a maximum thickness.
pub fn search_single_material(
  material : Material,
  energy : Double,
  target_transmission : Double,
  maximum_thickness : Double,
  step : Double,
) -> DesignSearchResult {
  let stride = if step <= 0.0 { 1.0 } else { step }
  let limit = if maximum_thickness < 0.0 { 0.0 } else { maximum_thickness }
  let mut thickness = 0.0
  let mut evaluated = 0
  let mut best : ShieldingDesign? = None
  while thickness <= limit + 1.0e-12 {
    let design = evaluate_design(
      [ShieldingLayer::new(material, thickness)],
      energy,
      target_transmission,
    )
    evaluated = evaluated + 1
    if design.meets_target {
      best = Some(design)
      break
    }
    thickness = thickness + stride
  }
  {
    target_transmission,
    candidates_evaluated: evaluated,
    feasible: best is Some(_),
    best_design: best,
  }
}

///|
/// Searches several candidate materials and chooses the thinnest feasible one.
pub fn search_materials(
  materials : Array[Material],
  energy : Double,
  target_transmission : Double,
  maximum_thickness : Double,
  step : Double,
) -> DesignSearchResult {
  let mut evaluated = 0
  let mut best : ShieldingDesign? = None
  let mut i = 0
  while i < materials.length() {
    let result = search_single_material(
      materials[i],
      energy,
      target_transmission,
      maximum_thickness,
      step,
    )
    evaluated = evaluated + result.candidates_evaluated
    match result.best_design {
      Some(candidate) =>
        match best {
          None => best = Some(candidate)
          Some(current) =>
            if candidate.total_thickness < current.total_thickness {
              best = Some(candidate)
            }
        }
      None => ()
    }
    i = i + 1
  }
  {
    target_transmission,
    candidates_evaluated: evaluated,
    feasible: best is Some(_),
    best_design: best,
  }
}

///|
/// Exhaustively searches a two-material stack on a regular thickness grid.
pub fn search_two_layer_grid(
  first : Material,
  second : Material,
  energy : Double,
  target_transmission : Double,
  maximum_first : Double,
  maximum_second : Double,
  step : Double,
) -> DesignSearchResult {
  let stride = if step <= 0.0 { 1.0 } else { step }
  let first_limit = if maximum_first < 0.0 { 0.0 } else { maximum_first }
  let second_limit = if maximum_second < 0.0 { 0.0 } else { maximum_second }
  let mut x = 0.0
  let mut evaluated = 0
  let mut best : ShieldingDesign? = None
  while x <= first_limit + 1.0e-12 {
    let mut y = 0.0
    while y <= second_limit + 1.0e-12 {
      let design = evaluate_design(
        [ShieldingLayer::new(first, x), ShieldingLayer::new(second, y)],
        energy,
        target_transmission,
      )
      evaluated = evaluated + 1
      if design.meets_target {
        match best {
          None => best = Some(design)
          Some(current) =>
            if design.total_thickness < current.total_thickness {
              best = Some(design)
            }
        }
      }
      y = y + stride
    }
    x = x + stride
  }
  {
    target_transmission,
    candidates_evaluated: evaluated,
    feasible: best is Some(_),
    best_design: best,
  }
}

///|
/// Converts a requested percentage reduction into a transmission target.
pub fn reduction_to_transmission(reduction_percent : Double) -> Double {
  let reduction = if reduction_percent < 0.0 {
    0.0
  } else if reduction_percent > 100.0 {
    100.0
  } else {
    reduction_percent
  }
  1.0 - reduction / 100.0
}

///|
/// Compares the exact and narrow-beam estimates for an assembly.
pub fn compare_analytical_models(
  layers : Array[ShieldingLayer],
  energy : Double,
) -> (Double, Double, Double) {
  let stack = LayerStack::from_layers(layers)
  let narrow = stack.analytic_transmission(energy)
  let buildup = stack.analytic_buildup_transmission(energy)
  (narrow, buildup, if narrow <= 0.0 { 0.0 } else { buildup / narrow })
}
