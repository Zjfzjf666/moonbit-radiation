// CLI executable for moonbit-radiation library

///|
fn format_double(val : Double, decimals : Int) -> String {
  if val.is_nan() {
    return "NaN"
  }
  if val.is_inf() {
    return "Inf"
  }
  if val < 0.0 {
    return "-" + format_double(-val, decimals)
  }

  let mut factor = 1.0
  let mut i = 0
  while i < decimals {
    factor = factor * 10.0
    i = i + 1
  }
  let rounded = (val * factor + 0.5).floor()
  let int_part = rounded.to_int()
  let s = int_part.to_string()
  let len = s.length()
  if decimals > 0 {
    if len <= decimals {
      let mut pad = "0."
      let mut j = 0
      while j < decimals - len {
        pad = pad + "0"
        j = j + 1
      }
      pad + s
    } else {
      let int_str = s.sub(start=0, end=len - decimals).to_owned()
      let frac_str = s.sub(start=len - decimals, end=len).to_owned()
      int_str + "." + frac_str
    }
  } else {
    s
  }
}

///|
fn main {
  println("================================================================")
  println("   MoonBit Radiation Transport & Shielding Estimation Library   ")
  println("================================================================")

  // 1. Configure the shielding configuration
  let pb = @lib.Material::lead()
  let concrete = @lib.Material::concrete()

  let layer1 = @lib.ShieldingLayer::{ material: pb, thickness: 5.0 } // 5 cm Lead
  let layer2 = @lib.ShieldingLayer::{ material: concrete, thickness: 20.0 } // 20 cm Concrete
  let layers = [layer1, layer2]

  let source_energy = 1.25 // MeV (Average energy of Co-60 source)

  println("Physical Shielding Geometry Configuration:")
  println(
    "  Source Gamma-Ray Energy: " + format_double(source_energy, 2) + " MeV",
  )
  println(
    "  Layer 1: " +
    layer1.material.name +
    " (" +
    format_double(layer1.thickness, 1) +
    " cm)",
  )
  println(
    "  Layer 2: " +
    layer2.material.name +
    " (" +
    format_double(layer2.thickness, 1) +
    " cm)",
  )
  println("----------------------------------------------------------------")

  // 2. Analytical Calculations
  println(
    "Material Cross-Sections at " + format_double(source_energy, 2) + " MeV:",
  )

  let pb_mu = pb.get_total_mu(source_energy)
  let pb_hvl = @lib.half_value_layer(pb_mu)
  let pb_tvl = @lib.tenth_value_layer(pb_mu)

  let conc_mu = concrete.get_total_mu(source_energy)
  let conc_hvl = @lib.half_value_layer(conc_mu)
  let conc_tvl = @lib.tenth_value_layer(conc_mu)

  println("  Lead:")
  println("    Linear Attenuation (mu): " + format_double(pb_mu, 5) + " cm^-1")
  println("    Half-Value Layer (HVL):  " + format_double(pb_hvl, 4) + " cm")
  println("    Tenth-Value Layer (TVL): " + format_double(pb_tvl, 4) + " cm")

  println("  Concrete:")
  println(
    "    Linear Attenuation (mu): " + format_double(conc_mu, 5) + " cm^-1",
  )
  println("    Half-Value Layer (HVL):  " + format_double(conc_hvl, 4) + " cm")
  println("    Tenth-Value Layer (TVL): " + format_double(conc_tvl, 4) + " cm")

  // Analytical multi-layer shielding result
  let i0 = 1.0
  let i_analytical = @lib.multi_layer_attenuation(i0, layers, source_energy)
  let i_no_buildup = i0 *
    @math.exp(-(pb_mu * layer1.thickness + conc_mu * layer2.thickness))

  println("----------------------------------------------------------------")
  println("Analytical Attenuation Estimation (Broder's Buildup Formula):")
  println(
    "  Transmitted Intensity (No Buildup): " +
    format_double(i_no_buildup * 100.0, 4) +
    "%",
  )
  println(
    "  Transmitted Intensity (With Buildup): " +
    format_double(i_analytical * 100.0, 4) +
    "%",
  )

  // 3. Monte Carlo Simulation
  println("----------------------------------------------------------------")
  println("Running Monte Carlo Simulation (Woodcock Tracking)...")

  let config = @lib.MCConfig::{
    source_energy,
    layers,
    num_histories: 20000,
    batch_count: 20,
    seed: 9876543210L,
    record_histories: true,
  }

  let mc_result = @lib.run_simulation(config)

  println("Monte Carlo Simulation Results (20,000 histories):")
  println(
    "  Transmission Rate (Fraction):  " +
    format_double(mc_result.transmission_fraction * 100.0, 4) +
    "%",
  )
  println(
    "  Statistical Error (SEM):       ±" +
    format_double(mc_result.transmission_sem * 100.0, 4) +
    "%",
  )
  println(
    "  Absorbed Fraction:             " +
    format_double(mc_result.absorbed_fraction * 100.0, 2) +
    "%",
  )
  println(
    "  Backscattered Fraction:        " +
    format_double(mc_result.backscatter_fraction * 100.0, 2) +
    "%",
  )
  println(
    "  Mean Transmitted Energy:       " +
    format_double(mc_result.mean_transmitted_energy, 4) +
    " MeV",
  )

  println("  Energy Deposition per Layer:")
  let dep1 = mc_result.energy_deposition[0]
  let dep2 = mc_result.energy_deposition[1]
  println(
    "    Layer 1 (Lead):              " +
    format_double(dep1, 5) +
    " MeV/history",
  )
  println(
    "    Layer 2 (Concrete):          " +
    format_double(dep2, 5) +
    " MeV/history",
  )

  // 4. Sample Particle History Logs
  println("----------------------------------------------------------------")
  println("Sample Particle History Logs (Compton scattering progression):")

  let histories = mc_result.histories
  let num_hist = histories.length()
  let mut h_idx = 0
  while h_idx < num_hist && h_idx < 3 {
    let hist = histories[h_idx]
    println("  Particle History #" + hist.id.to_string() + ":")
    let num_steps = hist.steps.length()
    let mut s_idx = 0
    while s_idx < num_steps {
      let step = hist.steps[s_idx]
      let event_str = match step.event_type {
        @lib.InteractionType::Source => "Source Creation "
        @lib.InteractionType::Photoelectric => "Photoelectric Abs"
        @lib.InteractionType::Compton => "Compton Scatter "
        @lib.InteractionType::PairProduction => "Pair Production "
        @lib.InteractionType::Escape => "Backscattered   "
        @lib.InteractionType::Transmit => "Transmitted     "
      }
      let pos_str = "(" +
        format_double(step.position.x, 2) +
        ", " +
        format_double(step.position.y, 2) +
        ", " +
        format_double(step.position.z, 2) +
        ")"
      println(
        "    Step " +
        s_idx.to_string() +
        ": " +
        event_str +
        " at pos=" +
        pos_str +
        ", Energy=" +
        format_double(step.energy, 4) +
        " MeV",
      )
      s_idx = s_idx + 1
    }
    h_idx = h_idx + 1
  }
  println("================================================================")
}
