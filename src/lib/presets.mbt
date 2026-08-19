// Reproducible scenario presets used by examples and acceptance checks.

///|
/// Returns the canonical lead-plus-concrete shielding wall.
pub fn lead_concrete_wall(
  lead_thickness : Double,
  concrete_thickness : Double,
) -> Array[ShieldingLayer] {
  [
    ShieldingLayer::new(Material::lead(), lead_thickness),
    ShieldingLayer::new(Material::concrete(), concrete_thickness),
  ]
}

///|
/// Returns a steel-plus-concrete industrial wall.
pub fn iron_concrete_wall(
  iron_thickness : Double,
  concrete_thickness : Double,
) -> Array[ShieldingLayer] {
  [
    ShieldingLayer::new(Material::iron(), iron_thickness),
    ShieldingLayer::new(Material::concrete(), concrete_thickness),
  ]
}

///|
/// Returns a water phantom assembly for medical-physics examples.
pub fn water_phantom(depth : Double) -> Array[ShieldingLayer] {
  [ShieldingLayer::new(Material::water(), depth)]
}

///|
/// Returns a compact air gap followed by a lead collimator.
pub fn air_lead_collimator(
  air_gap : Double,
  lead_thickness : Double,
) -> Array[ShieldingLayer] {
  [
    ShieldingLayer::new(Material::air(), air_gap),
    ShieldingLayer::new(Material::lead(), lead_thickness),
  ]
}

///|
/// Returns all built-in materials in a stable order.
pub fn standard_materials() -> Array[Material] {
  [
    Material::lead(),
    Material::iron(),
    Material::concrete(),
    Material::water(),
    Material::air(),
  ]
}

///|
/// Returns representative calibration energies in MeV.
pub fn calibration_energies() -> Array[Double] {
  [0.05, 0.1, 0.122, 0.356, 0.511, 0.662, 1.0, 1.25, 2.0, 5.0, 10.0]
}

///|
/// Creates a standard Cobalt-60 pencil-beam source.
pub fn cobalt_60_pencil_source() -> SourceConfig {
  SourceConfig::pencil(
    EnergySpectrum::cobalt_60(),
    Vector3::zero(),
    Vector3::new(0.0, 0.0, 1.0),
  )
}

///|
/// Creates an isotropic Cesium-137 point source.
pub fn cesium_137_point_source() -> SourceConfig {
  SourceConfig::isotropic(EnergySpectrum::cesium_137(), Vector3::zero())
}

///|
/// Creates the command-line demo configuration for the extended runner.
pub fn demo_transport_options(histories : Int) -> TransportOptions {
  let source = cobalt_60_pencil_source()
  let options = TransportOptions::defaults(
    source,
    lead_concrete_wall(5.0, 20.0),
  )
  options.histories = if histories <= 0 { 1 } else { histories }
  options.batches = if options.histories < 20 { 1 } else { 20 }
  options.record_histories = true
  options.history_limit = 3
  options
}

///|
/// Creates a small deterministic legacy configuration for tests.
pub fn small_legacy_config(histories : Int, seed : Int64) -> MCConfig {
  MCConfig::{
    source_energy: 0.662,
    layers: [ShieldingLayer::new(Material::lead(), 1.0)],
    num_histories: if histories <= 0 {
      1
    } else {
      histories
    },
    batch_count: 1,
    seed,
    record_histories: false,
  }
}

///|
/// Scales all layer thicknesses without changing their materials.
pub fn scale_layers(
  layers : Array[ShieldingLayer],
  factor : Double,
) -> Array[ShieldingLayer] {
  let result = []
  let multiplier = if factor < 0.0 { 0.0 } else { factor }
  let mut i = 0
  while i < layers.length() {
    result.push(
      ShieldingLayer::new(layers[i].material, layers[i].thickness * multiplier),
    )
    i = i + 1
  }
  result
}

///|
/// Reverses the physical order of a shielding assembly.
pub fn reverse_layers(layers : Array[ShieldingLayer]) -> Array[ShieldingLayer] {
  let result = []
  let mut i = layers.length() - 1
  while i >= 0 {
    result.push(layers[i])
    i = i - 1
  }
  result
}

///|
/// Computes the mass per square centimetre of an assembly.
pub fn areal_density(layers : Array[ShieldingLayer]) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < layers.length() {
    total = total + layers[i].thickness * layers[i].material.density
    i = i + 1
  }
  total
}

///|
/// Finds the material with the highest attenuation coefficient at an energy.
pub fn strongest_material(energy : Double) -> Material {
  let materials = standard_materials()
  let mut best = materials[0]
  let mut coefficient = best.get_total_mu(energy)
  let mut i = 1
  while i < materials.length() {
    let candidate = materials[i]
    let value = candidate.get_total_mu(energy)
    if value > coefficient {
      best = candidate
      coefficient = value
    }
    i = i + 1
  }
  best
}
