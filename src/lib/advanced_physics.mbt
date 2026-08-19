// Additional photon interaction, shielding, and unit-conversion primitives.

///|
/// Energy in one mega-electronvolt expressed in joules.
pub let mev_to_joule : Double = 1.602176634e-13

///|
/// Electron rest energy in mega-electronvolts.
pub let electron_rest_energy_mev : Double = 0.51099895

///|
/// A material's linear interaction coefficients at one energy.
pub(all) struct CrossSectionBreakdown {
  total : Double
  photoelectric : Double
  compton : Double
  pair_production : Double
} derive(Debug)

///|
/// Returns linear cross sections for a material at an energy.
pub fn Material::cross_sections(
  self : Material,
  energy : Double,
) -> CrossSectionBreakdown {
  {
    total: self.get_total_mu(energy),
    photoelectric: self.get_photoelectric_mu(energy),
    compton: self.get_compton_mu(energy),
    pair_production: self.get_pair_prod_mu(energy),
  }
}

///|
/// Returns the sum of the explicitly modelled interaction channels.
pub fn CrossSectionBreakdown::modelled_total(
  self : CrossSectionBreakdown,
) -> Double {
  self.photoelectric + self.compton + self.pair_production
}

///|
/// Returns the probability of one interaction channel.
pub fn CrossSectionBreakdown::probability(
  self : CrossSectionBreakdown,
  interaction : InteractionType,
) -> Double {
  let total = self.modelled_total()
  if total <= 0.0 {
    return 0.0
  }
  let value = match interaction {
    InteractionType::Photoelectric => self.photoelectric
    InteractionType::Compton => self.compton
    InteractionType::PairProduction => self.pair_production
    _ => 0.0
  }
  value / total
}

///|
/// Returns the name of the dominant modelled interaction channel.
pub fn CrossSectionBreakdown::dominant(
  self : CrossSectionBreakdown,
) -> InteractionType {
  if self.photoelectric >= self.compton &&
    self.photoelectric >= self.pair_production {
    InteractionType::Photoelectric
  } else if self.compton >= self.pair_production {
    InteractionType::Compton
  } else {
    InteractionType::PairProduction
  }
}

///|
/// Computes the Compton scattered photon energy from its angle cosine.
pub fn compton_scattered_energy(energy : Double, cos_theta : Double) -> Double {
  if energy <= 0.0 {
    return 0.0
  }
  let c = if cos_theta < -1.0 {
    -1.0
  } else if cos_theta > 1.0 {
    1.0
  } else {
    cos_theta
  }
  energy / (1.0 + energy / electron_rest_energy_mev * (1.0 - c))
}

///|
/// Computes the recoil electron energy for a Compton event.
pub fn compton_recoil_energy(energy : Double, cos_theta : Double) -> Double {
  let scattered = compton_scattered_energy(energy, cos_theta)
  let value = energy - scattered
  if value < 0.0 {
    0.0
  } else {
    value
  }
}

///|
/// Recovers the angle cosine from incident and scattered energies.
pub fn compton_cosine_from_energies(
  incident : Double,
  scattered : Double,
) -> Double {
  if incident <= 0.0 || scattered <= 0.0 {
    return 1.0
  }
  let raw = 1.0 - electron_rest_energy_mev * (1.0 / scattered - 1.0 / incident)
  if raw < -1.0 {
    -1.0
  } else if raw > 1.0 {
    1.0
  } else {
    raw
  }
}

///|
/// Klein-Nishina differential weight up to a common normalization.
pub fn klein_nishina_weight(energy : Double, cos_theta : Double) -> Double {
  if energy <= 0.0 {
    return 0.0
  }
  let scattered = compton_scattered_energy(energy, cos_theta)
  let ratio = scattered / energy
  let sine_squared = 1.0 - cos_theta * cos_theta
  0.5 * ratio * ratio * (ratio + 1.0 / ratio - sine_squared)
}

///|
/// Returns whether pair production is kinematically allowed.
pub fn pair_production_allowed(energy : Double) -> Bool {
  energy >= 2.0 * electron_rest_energy_mev
}

///|
/// Computes the wavelength of a photon in nanometres.
pub fn photon_wavelength_nm(energy : Double) -> Double {
  if energy <= 0.0 {
    0.0
  } else {
    1.239841984e-3 / energy
  }
}

///|
/// Converts MeV to joules.
pub fn energy_mev_to_joule(energy : Double) -> Double {
  energy * mev_to_joule
}

///|
/// Converts joules to MeV.
pub fn energy_joule_to_mev(energy : Double) -> Double {
  energy / mev_to_joule
}

///|
/// Converts an attenuation fraction into decibels.
pub fn transmission_to_db(transmission : Double) -> Double {
  if transmission <= 0.0 {
    0.0
  } else {
    -10.0 * @math.log10(transmission)
  }
}

///|
/// Returns the optical depth needed for a target fraction under narrow-beam
/// attenuation.
pub fn required_optical_depth(target_transmission : Double) -> Double {
  if target_transmission <= 0.0 {
    0.0
  } else if target_transmission >= 1.0 {
    0.0
  } else {
    -@math.ln(target_transmission)
  }
}

///|
/// Returns the material thickness required to meet a target transmission.
pub fn required_material_thickness(
  material : Material,
  energy : Double,
  target_transmission : Double,
) -> Double {
  let mu = material.get_total_mu(energy)
  if mu <= 0.0 {
    0.0
  } else {
    required_optical_depth(target_transmission) / mu
  }
}

///|
/// Computes the narrow-beam transmission through the stack.
pub fn LayerStack::analytic_transmission(
  self : LayerStack,
  energy : Double,
) -> Double {
  @math.exp(-self.optical_depth(energy))
}

///|
/// Computes the legacy Taylor/Broder estimate through the stack.
pub fn LayerStack::analytic_buildup_transmission(
  self : LayerStack,
  energy : Double,
) -> Double {
  multi_layer_attenuation(1.0, self.layers, energy)
}

///|
/// Converts an energy fluence to a simple kerma estimate in gray.
/// `mu_en_over_rho` is in cm^2/g and fluence is in MeV/cm^2.
pub fn kerma_from_energy_fluence(
  energy_fluence_mev_per_cm2 : Double,
  mass_energy_absorption_cm2_per_g : Double,
) -> Double {
  let joule_per_cm2 = energy_fluence_mev_per_cm2 * mev_to_joule
  joule_per_cm2 * mass_energy_absorption_cm2_per_g * 1000.0
}

///|
/// Estimates the mass energy-absorption coefficient from explicit channels.
pub fn approximate_mass_energy_absorption(
  material : Material,
  energy : Double,
) -> Double {
  let cross = material.cross_sections(energy)
  let total = cross.modelled_total()
  if material.density <= 0.0 || total <= 0.0 {
    return 0.0
  }
  let photo = cross.photoelectric * 0.97
  let compton = cross.compton *
    (energy / (energy + electron_rest_energy_mev)) *
    0.5
  let pair = cross.pair_production * 0.9
  (photo + compton + pair) / material.density
}

///|
/// Returns the average energy deposited per interaction in a material.
pub fn average_deposit_fraction(material : Material, energy : Double) -> Double {
  let cross = material.cross_sections(energy)
  let total = cross.modelled_total()
  if total <= 0.0 {
    0.0
  } else {
    let photo = cross.photoelectric
    let compton = cross.compton * energy / (energy + electron_rest_energy_mev)
    let pair = cross.pair_production
    (photo + compton + pair) / total
  }
}

///|
/// Returns the linear attenuation coefficient in inverse millimetres.
pub fn linear_mu_mm(material : Material, energy : Double) -> Double {
  material.get_total_mu(energy) * 10.0
}

///|
/// Returns a stable effective coefficient for an energy interval midpoint.
pub fn interval_average_mu(
  material : Material,
  interval : EnergyInterval,
) -> Double {
  let lo = if interval.lower <= 0.0 { 1.0e-6 } else { interval.lower }
  let hi = if interval.upper > lo { interval.upper } else { lo }
  let mid = (lo + hi) * 0.5
  (
    material.get_total_mu(lo) +
    4.0 * material.get_total_mu(mid) +
    material.get_total_mu(hi)
  ) /
  6.0
}
