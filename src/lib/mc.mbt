// Monte Carlo radiation transport simulation engine

///|
/// Helper to get the material and layer index at a given z-position.
/// Returns None if the position is outside the shield.
fn get_material_at(
  z : Double,
  layers : Array[ShieldingLayer],
) -> (Material, Int)? {
  let mut current_z = 0.0
  let n = layers.length()
  let mut i = 0
  while i < n {
    let layer = layers[i]
    let next_z = current_z + layer.thickness
    if z >= current_z && z < next_z {
      return Some((layer.material, i))
    }
    current_z = next_z
    i = i + 1
  }
  None
}

///|
/// Samples the Compton scattering polar angle cosine and the new energy
/// using Kahn's rejection method from the Klein-Nishina distribution.
fn sample_compton_scattering(prng : PRNG, energy : Double) -> (Double, Double) {
  let alpha = energy / 0.511
  let mut cos_theta = 0.0
  let mut new_energy = 0.0

  while true {
    let r1 = prng.next_double()
    let r2 = prng.next_double()

    if prng.next_double() < (1.0 + 2.0 * alpha) / (9.0 + 2.0 * alpha) {
      let temp = 1.0 + 2.0 * alpha * r1
      if r2 <= 4.0 / temp * (1.0 - 1.0 / temp) {
        cos_theta = 1.0 - (temp - 1.0) / alpha
        new_energy = energy / temp
        break
      }
    } else {
      let temp = (1.0 + 2.0 * alpha) / (1.0 + 2.0 * alpha * r1)
      cos_theta = 1.0 - (temp - 1.0) / alpha
      if r2 <= 0.5 * (cos_theta * cos_theta + 1.0 / temp) {
        new_energy = energy / temp
        break
      }
    }
  }
  (new_energy, cos_theta)
}

///|
/// Rotates the direction vector given polar scattering angle cosine and azimuthal angle.
fn rotate_direction(dir : Vector3, cos_theta : Double, phi : Double) -> Vector3 {
  let sin_theta = (1.0 - cos_theta * cos_theta).sqrt()
  let cos_phi = @math.cos(phi)
  let sin_phi = @math.sin(phi)

  let u = dir.x
  let v = dir.y
  let w = dir.z

  if w.abs() > 0.9999 {
    let sign = if w > 0.0 { 1.0 } else { -1.0 }
    let u_new = sin_theta * cos_phi
    let v_new = sin_theta * sin_phi
    let w_new = cos_theta * sign
    Vector3::new(u_new, v_new, w_new).normalize()
  } else {
    let denom = (1.0 - w * w).sqrt()
    let u_new = u * cos_theta +
      sin_theta / denom * (u * w * cos_phi - v * sin_phi)
    let v_new = v * cos_theta +
      sin_theta / denom * (v * w * cos_phi + u * sin_phi)
    let w_new = w * cos_theta - denom * sin_theta * cos_phi
    Vector3::new(u_new, v_new, w_new).normalize()
  }
}

///|
fn empty_mc_result(layer_count : Int) -> MCResult {
  MCResult::{
    transmission_fraction: 0.0,
    transmission_sem: 0.0,
    absorbed_fraction: 0.0,
    backscatter_fraction: 0.0,
    mean_transmitted_energy: 0.0,
    energy_deposition: Array::make(layer_count, 0.0),
    histories: [],
  }
}

///|
/// Runs the Monte Carlo simulation based on configuration.
pub fn run_simulation(config : MCConfig) -> MCResult {
  let valid = try {
    validate_mc_config(config)
    true
  } catch {
    _ => false
  }
  if !valid {
    return empty_mc_result(config.layers.length())
  }
  let prng = PRNG::new(config.seed)
  let num_layers = config.layers.length()

  // Accumulated statistics
  let mut total_transmitted = 0.0
  let mut total_absorbed = 0.0
  let mut total_backscattered = 0.0
  let mut total_transmitted_energy = 0.0
  let global_energy_dep = Array::make(num_layers, 0.0)

  // For batch-variance statistical error estimation
  let m = config.batch_count
  let batch_sizes = Array::make(m, config.num_histories / m)
  let mut remainder = config.num_histories % m
  let mut batch_setup = 0
  while batch_setup < m {
    if remainder > 0 {
      batch_sizes[batch_setup] = batch_sizes[batch_setup] + 1
      remainder = remainder - 1
    }
    batch_setup = batch_setup + 1
  }
  let batch_trans_rates = Array::make(m, 0.0)

  let recorded_histories = []

  // Pre-calculate shield total thickness
  let mut shield_thickness = 0.0
  let mut k = 0
  while k < num_layers {
    shield_thickness = shield_thickness + config.layers[k].thickness
    k = k + 1
  }

  // Iterate over batches
  let mut b = 0
  let mut history_offset = 0
  while b < m {
    let mut batch_trans = 0
    let mut h = 0
    while h < batch_sizes[b] {
      let history_id = history_offset + h
      let particle = Particle::{
        position: Vector3::new(0.0, 0.0, 0.0),
        direction: Vector3::new(0.0, 0.0, 1.0),
        energy: config.source_energy,
        weight: 1.0,
        status: ParticleStatus::Active,
      }

      let steps = []
      if config.record_histories && history_id < 20 { // only record first 20 histories to keep logs readable
        steps.push(HistoryStep::{
          position: particle.position,
          energy: particle.energy,
          weight: particle.weight,
          event_type: InteractionType::Source,
        })
      }

      // Tracking loop using Woodcock tracking (delta-tracking)
      while particle.status == ParticleStatus::Active {
        let energy = particle.energy

        // 1. Find max total linear attenuation coefficient at current energy
        let mut mu_max = 0.0
        let mut i = 0
        while i < num_layers {
          let layer = config.layers[i]
          let mu = layer.material.get_total_mu(energy)
          if mu > mu_max {
            mu_max = mu
          }
          i = i + 1
        }

        if mu_max <= 0.0 {
          particle.status = ParticleStatus::Transmitted
          if config.record_histories && history_id < 20 {
            steps.push(HistoryStep::{
              position: particle.position,
              energy: particle.energy,
              weight: particle.weight,
              event_type: InteractionType::Transmit,
            })
          }
          break
        }

        // 2. Sample tentative step length
        let xi = prng.next_double()
        let xi_safe = if xi < 1.0e-15 { 1.0e-15 } else { xi }
        let s = -@math.ln(xi_safe) / mu_max

        // Tentative collision position
        let new_z = particle.position.z + s * particle.direction.z

        // 3. Find material at new position
        match get_material_at(new_z, config.layers) {
          None =>
            // Particle left the shield
            if particle.direction.z > 0.0 {
              particle.status = ParticleStatus::Transmitted
              particle.position = particle.position.add(
                particle.direction.scale(s),
              )
              if config.record_histories && history_id < 20 {
                steps.push(HistoryStep::{
                  position: particle.position,
                  energy: particle.energy,
                  weight: particle.weight,
                  event_type: InteractionType::Transmit,
                })
              }
            } else {
              particle.status = ParticleStatus::Backscattered
              particle.position = particle.position.add(
                particle.direction.scale(s),
              )
              if config.record_histories && history_id < 20 {
                steps.push(HistoryStep::{
                  position: particle.position,
                  energy: particle.energy,
                  weight: particle.weight,
                  event_type: InteractionType::Escape,
                })
              }
            }
          Some((mat, idx)) => {
            // Tentative collision site inside layer `idx`
            let mu_real = mat.get_total_mu(energy)
            let prob_accept = mu_real / mu_max

            if prng.next_double() < prob_accept {
              // Real collision! Move particle to collision site
              particle.position = particle.position.add(
                particle.direction.scale(s),
              )

              // Sample physical process
              let pe = mat.get_photoelectric_mu(energy)
              let co = mat.get_compton_mu(energy)
              let pp = mat.get_pair_prod_mu(energy)
              let total_cross = pe + co + pp

              let r = prng.next_double() * total_cross
              if r < pe {
                // Photoelectric absorption
                particle.status = ParticleStatus::Absorbed
                global_energy_dep[idx] = global_energy_dep[idx] +
                  particle.energy * particle.weight
                if config.record_histories && history_id < 20 {
                  steps.push(HistoryStep::{
                    position: particle.position,
                    energy: particle.energy,
                    weight: particle.weight,
                    event_type: InteractionType::Photoelectric,
                  })
                }
              } else if r < pe + co {
                // Compton scattering
                let (new_energy, cos_theta) = sample_compton_scattering(
                  prng, energy,
                )
                let energy_lost = energy - new_energy
                global_energy_dep[idx] = global_energy_dep[idx] +
                  energy_lost * particle.weight

                let phi = prng.next_double() * 2.0 * 3.141592653589793
                particle.direction = rotate_direction(
                  particle.direction,
                  cos_theta,
                  phi,
                )
                particle.energy = new_energy

                if config.record_histories && history_id < 20 {
                  steps.push(HistoryStep::{
                    position: particle.position,
                    energy: particle.energy,
                    weight: particle.weight,
                    event_type: InteractionType::Compton,
                  })
                }
              } else {
                // Pair production (simplifying as complete absorption)
                particle.status = ParticleStatus::Absorbed
                global_energy_dep[idx] = global_energy_dep[idx] +
                  particle.energy * particle.weight
                if config.record_histories && history_id < 20 {
                  steps.push(HistoryStep::{
                    position: particle.position,
                    energy: particle.energy,
                    weight: particle.weight,
                    event_type: InteractionType::PairProduction,
                  })
                }
              }
            } else {
              // Virtual collision: move particle but do not change direction/energy/status
              particle.position = particle.position.add(
                particle.direction.scale(s),
              )
            }
          }
        }
      }

      // Update global tallies
      match particle.status {
        ParticleStatus::Transmitted => {
          total_transmitted = total_transmitted + 1.0
          total_transmitted_energy = total_transmitted_energy + particle.energy
          batch_trans = batch_trans + 1
        }
        ParticleStatus::Absorbed => total_absorbed = total_absorbed + 1.0
        ParticleStatus::Backscattered =>
          total_backscattered = total_backscattered + 1.0
        ParticleStatus::Active => ()
      }

      if config.record_histories && history_id < 20 {
        recorded_histories.push(ParticleHistory::{ id: history_id, steps })
      }

      h = h + 1
    }

    // Record batch transmission rate
    batch_trans_rates[b] = batch_trans.to_double() / batch_sizes[b].to_double()
    history_offset = history_offset + batch_sizes[b]
    b = b + 1
  }

  // Calculate average transmission fraction and standard error of the mean
  let mut sum_rates = 0.0
  let mut i = 0
  while i < m {
    sum_rates = sum_rates + batch_trans_rates[i]
    i = i + 1
  }
  let mean_trans = total_transmitted / config.num_histories.to_double()

  let mut sum_sq_diff = 0.0
  let mut j = 0
  while j < m {
    let diff = batch_trans_rates[j] - mean_trans
    sum_sq_diff = sum_sq_diff + diff * diff
    j = j + 1
  }
  let sem_trans = if m < 2 {
    0.0
  } else {
    let var_batch = sum_sq_diff / (m.to_double() - 1.0)
    (var_batch / m.to_double()).sqrt()
  }

  // Normalize energy deposition per history
  let final_energy_dep = Array::make(num_layers, 0.0)
  let mut l = 0
  while l < num_layers {
    final_energy_dep[l] = global_energy_dep[l] /
      config.num_histories.to_double()
    l = l + 1
  }

  MCResult::{
    transmission_fraction: mean_trans,
    transmission_sem: sem_trans,
    absorbed_fraction: total_absorbed / config.num_histories.to_double(),
    backscatter_fraction: total_backscattered / config.num_histories.to_double(),
    mean_transmitted_energy: if total_transmitted > 0.0 {
      total_transmitted_energy / total_transmitted
    } else {
      0.0
    },
    energy_deposition: final_energy_dep,
    histories: recorded_histories,
  }
}

///|
test "Compton scattering sampling physical bounds" {
  let prng = PRNG::new(12345L)

  let mut i = 0
  while i < 50 {
    let (new_energy, cos_theta) = sample_compton_scattering(prng, 1.0)

    assert_true(cos_theta >= -1.0 && cos_theta <= 1.0)
    assert_true(new_energy < 1.0)
    assert_true(new_energy > 0.0)

    let expected_new_energy = 1.0 / (1.0 + 1.0 / 0.511 * (1.0 - cos_theta))
    assert_true((new_energy - expected_new_energy).abs() <= 1.0e-6)

    i = i + 1
  }
}
