// Extended analog transport with explicit boundary handling and tallies.

///|
fn empty_interaction_tally() -> InteractionTally {
  {
    photoelectric: 0,
    compton: 0,
    pair_production: 0,
    virtual_collisions: 0,
    boundary_crossings: 0,
  }
}

///|
fn append_transport_event(
  events : Array[TransportEvent],
  step_index : Int,
  layer_index : Int,
  position : Vector3,
  incoming_energy : Double,
  outgoing_energy : Double,
  deposited_energy : Double,
  interaction : InteractionType,
) -> Unit {
  events.push(TransportEvent::{
    step_index,
    layer_index,
    position,
    incoming_energy,
    outgoing_energy,
    deposited_energy,
    interaction,
  })
}

///|
fn nudge_into_stack(position : Vector3, direction : Vector3) -> Vector3 {
  position.add(direction.scale(1.0e-10))
}

///|
fn record_transport_history(
  records : Array[TransportHistory],
  options : TransportOptions,
  id : Int,
  status : ParticleStatus,
  initial_energy : Double,
  final_energy : Double,
  path_length : Double,
  deposited_energy : Double,
  events : Array[TransportEvent],
) -> Unit {
  if options.record_histories && records.length() < options.history_limit {
    records.push(TransportHistory::{
      id,
      status,
      initial_energy,
      final_energy,
      path_length,
      deposited_energy,
      events,
    })
  }
}

///|
fn choose_collision_channel(
  material : Material,
  energy : Double,
  prng : PRNG,
) -> InteractionType {
  let cross = material.cross_sections(energy)
  let total = cross.modelled_total()
  if total <= 0.0 {
    return InteractionType::Photoelectric
  }
  let sample = prng.next_double() * total
  if sample < cross.photoelectric {
    InteractionType::Photoelectric
  } else if sample < cross.photoelectric + cross.compton {
    InteractionType::Compton
  } else {
    InteractionType::PairProduction
  }
}

///|
fn max_total_mu(layers : Array[ShieldingLayer], energy : Double) -> Double {
  let mut maximum = 0.0
  let mut i = 0
  while i < layers.length() {
    let value = layers[i].material.get_total_mu(energy)
    if value > maximum {
      maximum = value
    }
    i = i + 1
  }
  maximum
}

///|
fn finish_outside(
  particle : Particle,
  total_thickness : Double,
) -> ParticleStatus {
  if particle.direction.z > 0.0 && particle.position.z >= total_thickness {
    ParticleStatus::Transmitted
  } else if particle.direction.z < 0.0 && particle.position.z <= 0.0 {
    ParticleStatus::Backscattered
  } else {
    ParticleStatus::Active
  }
}

///|
fn update_batch_sem(batch_rates : Array[Double]) -> Double {
  if batch_rates.length() < 2 {
    return 0.0
  }
  confidence_from_batches(batch_rates).standard_error
}

///|
/// Runs an analog transport simulation over a discrete source spectrum.
///
/// The engine samples Woodcock tentative collisions, clips every step at the
/// next slab boundary, and reports both physical and virtual collision counts.
pub fn run_transport(options : TransportOptions) -> TransportResult {
  let validated = try {
    validate_transport_options(options)
    true
  } catch {
    _ => false
  }
  if !validated {
    return TransportResult::{
      histories: 0,
      transmitted: 0,
      absorbed: 0,
      backscattered: 0,
      cutoff: 0,
      transmission_fraction: 0.0,
      transmission_sem: 0.0,
      mean_transmitted_energy: 0.0,
      mean_deposited_energy: 0.0,
      energy_deposition: [],
      interaction_tallies: [],
      recorded_histories: [],
    }
  }

  let stack = LayerStack::from_layers(options.layers)
  let layers_count = options.layers.length()
  let prng = PRNG::new(options.seed)
  let deposition = Array::make(layers_count, 0.0)
  let tallies = Array::make(layers_count, empty_interaction_tally())
  let records = []
  let batches = if options.batches <= 0 { 1 } else { options.batches }
  let batch_sizes = Array::make(batches, options.histories / batches)
  let mut remainder = options.histories % batches
  let mut b = 0
  while b < batches {
    if remainder > 0 {
      batch_sizes[b] = batch_sizes[b] + 1
      remainder = remainder - 1
    }
    b = b + 1
  }
  let batch_rates = Array::make(batches, 0.0)
  let mut transmitted = 0
  let mut absorbed = 0
  let mut backscattered = 0
  let mut cutoff = 0
  let mut transmitted_energy = 0.0
  let mut total_deposited = 0.0
  let mut history_id = 0
  let mut batch_index = 0

  while batch_index < batches {
    let mut batch_transmitted = 0
    let mut sample_index = 0
    while sample_index < batch_sizes[batch_index] {
      let particle = options.source.sample_particle(prng)
      let initial_energy = particle.energy
      let events = []
      let mut path_length = 0.0
      let mut deposited = 0.0
      let mut steps = 0
      let mut cutoff_hit = false

      while particle.status == ParticleStatus::Active &&
            steps < options.max_steps {
        if particle.energy <= options.energy_cutoff {
          particle.status = ParticleStatus::Absorbed
          cutoff_hit = true
          break
        }
        match stack.material_at(particle.position.z) {
          None => {
            let outside_status = finish_outside(particle, stack.total_thickness)
            if outside_status != ParticleStatus::Active {
              particle.status = outside_status
              break
            }
            match stack.next_boundary(particle.position, particle.direction) {
              Some(hit) => {
                let distance = if hit.distance < 0.0 {
                  0.0
                } else {
                  hit.distance
                }
                particle.position = particle.position.add(
                  particle.direction.scale(distance),
                )
                path_length = path_length + distance
                particle.position = nudge_into_stack(
                  particle.position,
                  particle.direction,
                )
              }
              None =>
                particle.status = if particle.direction.z > 0.0 {
                  ParticleStatus::Transmitted
                } else {
                  ParticleStatus::Backscattered
                }
            }
          }
          Some((material, layer_index)) => {
            let maximum = max_total_mu(options.layers, particle.energy)
            if maximum <= 0.0 {
              particle.status = if particle.direction.z > 0.0 {
                ParticleStatus::Transmitted
              } else {
                ParticleStatus::Backscattered
              }
              break
            }
            let random = prng.next_double()
            let distance = -@math.ln(
                if random < 1.0e-15 {
                  1.0e-15
                } else {
                  random
                },
              ) /
              maximum
            let boundary_distance = match
              stack.next_boundary(particle.position, particle.direction) {
              Some(hit) => hit.distance
              None => distance + 1.0
            }
            if distance >= boundary_distance && boundary_distance >= 0.0 {
              particle.position = particle.position.add(
                particle.direction.scale(boundary_distance),
              )
              path_length = path_length + boundary_distance
              tallies[layer_index].boundary_crossings = tallies[layer_index].boundary_crossings +
                1
              particle.position = nudge_into_stack(
                particle.position,
                particle.direction,
              )
              steps = steps + 1
              continue
            }

            particle.position = particle.position.add(
              particle.direction.scale(distance),
            )
            path_length = path_length + distance
            let probability = material.get_total_mu(particle.energy) / maximum
            if prng.next_double() >= probability {
              tallies[layer_index].virtual_collisions = tallies[layer_index].virtual_collisions +
                1
              steps = steps + 1
              continue
            }

            let incoming = particle.energy
            let interaction = choose_collision_channel(material, incoming, prng)
            let mut outgoing = incoming
            let mut local_deposit = 0.0
            match interaction {
              InteractionType::Photoelectric => {
                local_deposit = incoming * particle.weight
                particle.status = ParticleStatus::Absorbed
                tallies[layer_index].photoelectric = tallies[layer_index].photoelectric +
                  1
              }
              InteractionType::PairProduction => {
                local_deposit = incoming * particle.weight
                particle.status = ParticleStatus::Absorbed
                tallies[layer_index].pair_production = tallies[layer_index].pair_production +
                  1
              }
              InteractionType::Compton => {
                let sampled = sample_compton_scattering(prng, incoming)
                outgoing = sampled.0
                let cosine = sampled.1
                local_deposit = (incoming - outgoing) * particle.weight
                particle.direction = rotate_direction(
                  particle.direction,
                  cosine,
                  2.0 * 3.141592653589793 * prng.next_double(),
                )
                particle.energy = outgoing
                tallies[layer_index].compton = tallies[layer_index].compton + 1
              }
              _ => ()
            }
            deposited = deposited + local_deposit
            deposition[layer_index] = deposition[layer_index] + local_deposit
            append_transport_event(
              events,
              steps,
              layer_index,
              particle.position,
              incoming,
              outgoing,
              local_deposit,
              interaction,
            )
            steps = steps + 1
          }
        }
      }

      if particle.status == ParticleStatus::Active {
        particle.status = ParticleStatus::Absorbed
        cutoff_hit = true
      }
      if cutoff_hit {
        cutoff = cutoff + 1
      } else {
        match particle.status {
          ParticleStatus::Transmitted => {
            transmitted = transmitted + 1
            batch_transmitted = batch_transmitted + 1
            transmitted_energy = transmitted_energy + particle.energy
          }
          ParticleStatus::Absorbed => absorbed = absorbed + 1
          ParticleStatus::Backscattered => backscattered = backscattered + 1
          ParticleStatus::Active => ()
        }
      }
      total_deposited = total_deposited + deposited
      record_transport_history(
        records,
        options,
        history_id,
        particle.status,
        initial_energy,
        particle.energy,
        path_length,
        deposited,
        events,
      )
      history_id = history_id + 1
      sample_index = sample_index + 1
    }
    batch_rates[batch_index] = batch_transmitted.to_double() /
      batch_sizes[batch_index].to_double()
    batch_index = batch_index + 1
  }

  let denominator = options.histories.to_double()
  let normalized_deposition = Array::make(layers_count, 0.0)
  let mut i = 0
  while i < layers_count {
    normalized_deposition[i] = deposition[i] / denominator
    i = i + 1
  }
  {
    histories: options.histories,
    transmitted,
    absorbed,
    backscattered,
    cutoff,
    transmission_fraction: transmitted.to_double() / denominator,
    transmission_sem: update_batch_sem(batch_rates),
    mean_transmitted_energy: if transmitted == 0 {
      0.0
    } else {
      transmitted_energy / transmitted.to_double()
    },
    mean_deposited_energy: total_deposited / denominator,
    energy_deposition: normalized_deposition,
    interaction_tallies: tallies,
    recorded_histories: records,
  }
}
