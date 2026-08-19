// Discrete spectra and source sampling.

///|
/// Creates an energy line. Negative probabilities are treated as zero by the
/// spectrum constructor so malformed input cannot create a negative weight.
pub fn EnergyLine::new(energy : Double, probability : Double) -> EnergyLine {
  {
    energy: if energy < 0.0 {
      0.0
    } else {
      energy
    },
    probability: if probability < 0.0 {
      0.0
    } else {
      probability
    },
  }
}

///|
/// Builds a spectrum and records the unnormalized probability sum.
pub fn EnergySpectrum::from_lines(lines : Array[EnergyLine]) -> EnergySpectrum {
  let mut total = 0.0
  let mut i = 0
  while i < lines.length() {
    if lines[i].probability > 0.0 {
      total = total + lines[i].probability
    }
    i = i + 1
  }
  { lines, total_probability: total }
}

///|
/// Returns an empty spectrum.
pub fn EnergySpectrum::empty() -> EnergySpectrum {
  { lines: [], total_probability: 0.0 }
}

///|
/// Returns a single-line spectrum.
pub fn EnergySpectrum::mono(energy : Double) -> EnergySpectrum {
  EnergySpectrum::from_lines([EnergyLine::new(energy, 1.0)])
}

///|
/// Returns the two principal gamma lines of a Cobalt-60 source.
pub fn EnergySpectrum::cobalt_60() -> EnergySpectrum {
  EnergySpectrum::from_lines([
    EnergyLine::new(1.1732, 0.5),
    EnergyLine::new(1.3325, 0.5),
  ])
}

///|
/// Returns a practical Cesium-137 gamma source spectrum.
pub fn EnergySpectrum::cesium_137() -> EnergySpectrum {
  EnergySpectrum::from_lines([EnergyLine::new(0.661657, 1.0)])
}

///|
/// Returns a new spectrum with probabilities normalized to one.
pub fn EnergySpectrum::normalize(self : EnergySpectrum) -> EnergySpectrum {
  if self.total_probability <= 0.0 {
    return EnergySpectrum::empty()
  }
  let normalized = []
  let mut i = 0
  while i < self.lines.length() {
    let line = self.lines[i]
    normalized.push(EnergyLine::{
      energy: line.energy,
      probability: line.probability / self.total_probability,
    })
    i = i + 1
  }
  { lines: normalized, total_probability: 1.0 }
}

///|
/// Returns the number of discrete energy lines.
pub fn EnergySpectrum::length(self : EnergySpectrum) -> Int {
  self.lines.length()
}

///|
/// Returns a line by index.
pub fn EnergySpectrum::line(self : EnergySpectrum, index : Int) -> EnergyLine? {
  self.lines.get(index)
}

///|
/// Samples one line using the spectrum's normalized cumulative distribution.
pub fn EnergySpectrum::sample(self : EnergySpectrum, prng : PRNG) -> Double {
  if self.lines.length() == 0 || self.total_probability <= 0.0 {
    return 0.0
  }
  let target = prng.next_double() * self.total_probability
  let mut cumulative = 0.0
  let mut i = 0
  while i < self.lines.length() {
    cumulative = cumulative + self.lines[i].probability
    if target <= cumulative {
      return self.lines[i].energy
    }
    i = i + 1
  }
  self.lines[self.lines.length() - 1].energy
}

///|
/// Computes the spectrum mean energy.
pub fn EnergySpectrum::mean_energy(self : EnergySpectrum) -> Double {
  if self.total_probability <= 0.0 {
    return 0.0
  }
  let mut sum = 0.0
  let mut i = 0
  while i < self.lines.length() {
    sum = sum + self.lines[i].energy * self.lines[i].probability
    i = i + 1
  }
  sum / self.total_probability
}

///|
/// Computes the population variance of the discrete spectrum.
pub fn EnergySpectrum::variance(self : EnergySpectrum) -> Double {
  if self.total_probability <= 0.0 {
    return 0.0
  }
  let mean = self.mean_energy()
  let mut sum = 0.0
  let mut i = 0
  while i < self.lines.length() {
    let delta = self.lines[i].energy - mean
    sum = sum + delta * delta * self.lines[i].probability
    i = i + 1
  }
  sum / self.total_probability
}

///|
/// Returns the lowest non-zero energy line.
pub fn EnergySpectrum::minimum_energy(self : EnergySpectrum) -> Double {
  if self.lines.length() == 0 {
    return 0.0
  }
  let mut value = self.lines[0].energy
  let mut i = 1
  while i < self.lines.length() {
    if self.lines[i].energy < value {
      value = self.lines[i].energy
    }
    i = i + 1
  }
  value
}

///|
/// Returns the highest energy line.
pub fn EnergySpectrum::maximum_energy(self : EnergySpectrum) -> Double {
  let mut value = 0.0
  let mut i = 0
  while i < self.lines.length() {
    if self.lines[i].energy > value {
      value = self.lines[i].energy
    }
    i = i + 1
  }
  value
}

///|
/// Creates a pencil-beam source at a position.
pub fn SourceConfig::pencil(
  spectrum : EnergySpectrum,
  position : Vector3,
  direction : Vector3,
) -> SourceConfig {
  {
    spectrum: spectrum.normalize(),
    position,
    direction: direction.normalize(),
    shape: BeamShape::Pencil,
    weight: 1.0,
  }
}

///|
/// Creates an isotropic point source.
pub fn SourceConfig::isotropic(
  spectrum : EnergySpectrum,
  position : Vector3,
) -> SourceConfig {
  {
    spectrum: spectrum.normalize(),
    position,
    direction: Vector3::new(0.0, 0.0, 1.0),
    shape: BeamShape::Isotropic,
    weight: 1.0,
  }
}

///|
/// Creates a cone source around a central direction.
pub fn SourceConfig::cone(
  spectrum : EnergySpectrum,
  position : Vector3,
  direction : Vector3,
  half_angle : Double,
) -> SourceConfig {
  {
    spectrum: spectrum.normalize(),
    position,
    direction: direction.normalize(),
    shape: BeamShape::Cone(
      half_angle=if half_angle < 0.0 { 0.0 } else { half_angle },
    ),
    weight: 1.0,
  }
}

///|
/// Creates a square planar source aperture.
pub fn SourceConfig::planar(
  spectrum : EnergySpectrum,
  position : Vector3,
  direction : Vector3,
  half_width : Double,
) -> SourceConfig {
  {
    spectrum: spectrum.normalize(),
    position,
    direction: direction.normalize(),
    shape: BeamShape::Planar(
      half_width=if half_width < 0.0 { 0.0 } else { half_width },
    ),
    weight: 1.0,
  }
}

///|
/// Sets a non-negative statistical source weight.
pub fn SourceConfig::with_weight(
  self : SourceConfig,
  weight : Double,
) -> SourceConfig {
  { ..self, weight: if weight < 0.0 { 0.0 } else { weight } }
}

///|
/// Samples a particle from the configured source.
pub fn SourceConfig::sample_particle(
  self : SourceConfig,
  prng : PRNG,
) -> Particle {
  let energy = self.spectrum.sample(prng)
  let (position, direction) = match self.shape {
    BeamShape::Pencil => (self.position, self.direction)
    BeamShape::Isotropic => {
      let cos_theta = 1.0 - 2.0 * prng.next_double()
      let phi = 2.0 * 3.141592653589793 * prng.next_double()
      (self.position, direction_from_angles(cos_theta, phi))
    }
    BeamShape::Cone(half_angle=angle) => {
      let max_cos = @math.cos(angle)
      let cos_theta = 1.0 - prng.next_double() * (1.0 - max_cos)
      let phi = 2.0 * 3.141592653589793 * prng.next_double()
      let local_direction = direction_from_angles(cos_theta, phi)
      (self.position, rotate_direction(self.direction, local_direction.z, phi))
    }
    BeamShape::Planar(half_width=width) => {
      let x = (2.0 * prng.next_double() - 1.0) * width
      let y = (2.0 * prng.next_double() - 1.0) * width
      (self.position.add(Vector3::new(x, y, 0.0)), self.direction)
    }
  }
  Particle::{
    position,
    direction: direction.normalize(),
    energy,
    weight: self.weight,
    status: ParticleStatus::Active,
  }
}
