// Types for moonbit-radiation library

///|
/// Represents a status of a tracked particle.
pub(all) enum ParticleStatus {
  Active
  Absorbed
  Transmitted
  Backscattered
} derive(Debug, Eq)

///|
/// Represents a type of physical interaction during simulation.
pub(all) enum InteractionType {
  Source
  Photoelectric
  Compton
  PairProduction
  Escape
  Transmit
} derive(Debug, Eq)

///|
/// A 3D vector for position or direction representation.
pub(all) struct Vector3 {
  x : Double
  y : Double
  z : Double
} derive(Debug, Eq)

///|
pub fn Vector3::new(x : Double, y : Double, z : Double) -> Vector3 {
  { x, y, z }
}

///|
pub fn Vector3::zero() -> Vector3 {
  { x: 0.0, y: 0.0, z: 0.0 }
}

///|
pub fn Vector3::add(self : Vector3, other : Vector3) -> Vector3 {
  { x: self.x + other.x, y: self.y + other.y, z: self.z + other.z }
}

///|
pub fn Vector3::scale(self : Vector3, factor : Double) -> Vector3 {
  { x: self.x * factor, y: self.y * factor, z: self.z * factor }
}

///|
pub fn Vector3::dot(self : Vector3, other : Vector3) -> Double {
  self.x * other.x + self.y * other.y + self.z * other.z
}

///|
pub fn Vector3::length(self : Vector3) -> Double {
  (self.x * self.x + self.y * self.y + self.z * self.z).sqrt()
}

///|
pub fn Vector3::normalize(self : Vector3) -> Vector3 {
  let len = self.length()
  if len > 0.0 {
    { x: self.x / len, y: self.y / len, z: self.z / len }
  } else {
    { x: 0.0, y: 0.0, z: 1.0 } // default direction along z-axis
  }
}

///|
/// Represents the state of a particle in the Monte Carlo simulation.
pub(all) struct Particle {
  mut position : Vector3
  mut direction : Vector3 // Unit vector
  mut energy : Double // MeV
  weight : Double // Particle statistical weight
  mut status : ParticleStatus
} derive(Debug, Eq)

///|
/// Represents a historical tracking step of a particle.
pub(all) struct HistoryStep {
  position : Vector3
  energy : Double
  weight : Double
  event_type : InteractionType
} derive(Debug, Eq)

///|
/// A complete particle history trace.
pub(all) struct ParticleHistory {
  id : Int
  steps : Array[HistoryStep]
} derive(Debug, Eq)

///|
/// Represents a physical shielding material.
pub(all) struct Material {
  name : String
  density : Double // g/cm^3
  // Cross-sections pre-tabulated for specific energy grid (MeV)
  energy_grid : Array[Double]
  mass_atten_total : Array[Double] // Total mass attenuation coefficient (cm^2/g)
  mass_photoelectric : Array[Double] // Photoelectric effect mass cross-section (cm^2/g)
  mass_compton : Array[Double] // Compton scattering mass cross-section (cm^2/g)
  mass_pair_prod : Array[Double] // Pair production mass cross-section (cm^2/g)
} derive(Debug)

///|
/// Represents a single layer in a shielding assembly.
pub(all) struct ShieldingLayer {
  material : Material
  thickness : Double // cm
} derive(Debug)

///|
/// Configuration for the Monte Carlo simulation.
pub(all) struct MCConfig {
  source_energy : Double // MeV
  layers : Array[ShieldingLayer]
  num_histories : Int
  batch_count : Int // For statistical error estimation
  seed : Int64
  record_histories : Bool // Set true to record individual steps (limit log size)
} derive(Debug)

///|
/// Summary results of the Monte Carlo simulation.
pub(all) struct MCResult {
  transmission_fraction : Double
  transmission_sem : Double // Standard Error of the Mean
  absorbed_fraction : Double
  backscatter_fraction : Double
  mean_transmitted_energy : Double
  energy_deposition : Array[Double] // MeV deposited per layer per history
  histories : Array[ParticleHistory] // Recorded histories (if configured)
} derive(Debug)
