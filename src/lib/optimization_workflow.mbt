// Multi-objective optimization workflows with explicit engineering constraints.

///|
/// Evaluates an optimization candidate with a source-weighted dose estimate.
pub fn score_candidate_with_source(
  candidate : OptimizationCandidate,
  source_rate_per_second : Double,
  dose_per_history : Double,
  target_dose_rate : Double,
) -> Double {
  let dose = dose_per_history.max(0.0) * source_rate_per_second.max(0.0)
  let excess = (dose - target_dose_rate.max(0.0)).max(0.0)
  candidate.score + excess * excess
}

///|
/// Applies a dose estimate to every candidate and returns a new array.
pub fn annotate_candidates_with_dose(
  candidates : Array[OptimizationCandidate],
  dose_per_history : Array[Double],
  source_rate_per_second : Double,
) -> Array[OptimizationCandidate] {
  let result = []
  let mut i = 0
  while i < candidates.length() {
    let dose = if i < dose_per_history.length() {
      dose_per_history[i].max(0.0) * source_rate_per_second.max(0.0)
    } else {
      candidates[i].dose_rate
    }
    result.push({ ..candidates[i], dose_rate: dose })
    i = i + 1
  }
  result
}

///|
/// Returns feasible candidates under a dose limit.
pub fn filter_dose_safe_candidates(
  candidates : Array[OptimizationCandidate],
  maximum_dose_rate : Double,
) -> Array[OptimizationCandidate] {
  candidates.filter(candidate => {
    candidate.feasible && candidate.dose_rate <= maximum_dose_rate.max(0.0)
  })
}

///|
/// Returns candidates ordered by a weighted engineering score.
pub fn rank_candidates_by_weights(
  candidates : Array[OptimizationCandidate],
  thickness_weight : Double,
  mass_weight : Double,
  dose_weight : Double,
) -> Array[OptimizationCandidate] {
  let scored = candidates.map(candidate => {
    let score = weighted_design_score(
      candidate.design.total_thickness,
      candidate.mass_grams,
      candidate.dose_rate,
      (thickness_weight, mass_weight, dose_weight),
    )
    { ..candidate, score, }
  })
  sort_candidates_by_score(scored)
}

///|
/// Returns the first feasible candidate with an adequate transmission margin.
pub fn select_margin_safe_candidate(
  candidates : Array[OptimizationCandidate],
  target_transmission : Double,
  minimum_margin : Double,
) -> OptimizationCandidate? {
  let ordered = sort_candidates_by_score(candidates)
  let mut i = 0
  while i < ordered.length() {
    let candidate = ordered[i]
    if candidate.feasible &&
      candidate.design.transmission <=
      design_target(target_transmission) - minimum_margin.max(0.0) {
      return Some(candidate)
    }
    i = i + 1
  }
  None
}

///|
/// Returns a candidate after applying manufacturing tolerance.
pub fn tolerant_candidate(
  candidate : OptimizationCandidate,
  tolerance : Double,
  energy_mev : Double,
) -> OptimizationCandidate {
  let design = expand_design_tolerance(candidate.design, tolerance, energy_mev)
  {
    ..candidate,
    design,
    mass_grams: design_mass_grams(design, 1.0),
    feasible: candidate.feasible &&
    design.transmission <= candidate.design.transmission,
  }
}

///|
/// Evaluates a design at low, nominal, and high energy points.
pub fn energy_triplet_candidates(
  material : Material,
  energies : Array[Double],
  thickness : Double,
  target : Double,
  objective : DesignObjective,
  constraints : Array[DesignConstraint],
  beam_area_cm2 : Double,
) -> Array[OptimizationCandidate] {
  let result = []
  if energies.length() == 0 {
    return result
  }
  let indices = [0, energies.length() / 2, energies.length() - 1]
  let mut i = 0
  while i < indices.length() {
    let design = evaluate_design(
      [ShieldingLayer::new(material, thickness)],
      energies[indices[i]],
      target,
    )
    result.push(
      make_optimization_candidate(
        design, objective, constraints, beam_area_cm2, 1.0, 0.0,
      ),
    )
    i = i + 1
  }
  result
}

///|
/// Selects a robust candidate that meets a target across a sampled envelope.
pub fn robust_candidate_from_designs(
  designs : Array[ShieldingDesign],
  energies : Array[Double],
  target : Double,
  objective : DesignObjective,
  constraints : Array[DesignConstraint],
  beam_area_cm2 : Double,
) -> OptimizationCandidate? {
  let candidates = []
  let mut i = 0
  while i < designs.length() {
    let mut robust = true
    let mut j = 0
    while j < energies.length() && robust {
      robust = LayerStack::from_layers(designs[i].layers).analytic_transmission(
          energies[j],
        ) <=
        design_target(target)
      j = j + 1
    }
    let candidate = make_optimization_candidate(
      designs[i],
      objective,
      constraints,
      beam_area_cm2,
      1.0,
      0.0,
    )
    if robust {
      candidates.push(candidate)
    }
    i = i + 1
  }
  select_best_candidate(candidates)
}

///|
/// Creates a discrete thickness optimizer for a multi-energy workload.
pub fn optimize_energy_envelope(
  material : Material,
  energies : Array[Double],
  maximum_thickness : Double,
  step_cm : Double,
  target : Double,
  objective : DesignObjective,
  constraints : Array[DesignConstraint],
  beam_area_cm2 : Double,
) -> OptimizationReport {
  let thicknesses = thickness_grid(maximum_thickness, step_cm)
  let designs = []
  let mut i = 0
  while i < thicknesses.length() {
    let layers = [ShieldingLayer::new(material, thicknesses[i])]
    let design = evaluate_design(
      layers,
      if energies.length() == 0 {
        1.0
      } else {
        energies[0]
      },
      target,
    )
    let robust_design = {
      ..design,
      transmission: worst_case_transmission(layers, energies),
      meets_target: meets_energy_envelope(layers, energies, target),
    }
    designs.push(robust_design)
    i = i + 1
  }
  let candidates = []
  i = 0
  while i < designs.length() {
    candidates.push(
      make_optimization_candidate(
        designs[i],
        objective,
        constraints,
        beam_area_cm2,
        1.0,
        0.0,
      ),
    )
    i = i + 1
  }
  optimization_report(
    candidates,
    objective,
    candidates.length(),
    select_best_candidate(candidates) is Some(_),
  )
}

///|
/// Computes the trade-off slope between two candidates.
pub fn candidate_tradeoff(
  first : OptimizationCandidate,
  second : OptimizationCandidate,
) -> (Double, Double, Double) {
  (
    safe_ratio(
      second.mass_grams - first.mass_grams,
      second.design.total_thickness - first.design.total_thickness,
    ),
    safe_ratio(
      second.cost_index - first.cost_index,
      second.design.total_thickness - first.design.total_thickness,
    ),
    safe_ratio(
      second.dose_rate - first.dose_rate,
      second.design.total_thickness - first.design.total_thickness,
    ),
  )
}

///|
/// Returns a knee candidate by minimizing normalized distance to the ideal point.
pub fn select_knee_candidate(
  candidates : Array[OptimizationCandidate],
) -> OptimizationCandidate? {
  let feasible = candidates.filter(candidate => candidate.feasible)
  if feasible.length() == 0 {
    return None
  }
  let min_mass = feasible
    .map(candidate => candidate.mass_grams)
    .fold(init=1.0e300, (value, item) => value.min(item))
  let min_dose = feasible
    .map(candidate => candidate.dose_rate)
    .fold(init=1.0e300, (value, item) => value.min(item))
  let min_thickness = feasible
    .map(candidate => candidate.design.total_thickness)
    .fold(init=1.0e300, (value, item) => value.min(item))
  let mut best = feasible[0]
  let mut best_distance = 1.0e300
  let mut i = 0
  while i < feasible.length() {
    let candidate = feasible[i]
    let distance = (candidate.mass_grams - min_mass) *
      (candidate.mass_grams - min_mass) +
      (candidate.dose_rate - min_dose) * (candidate.dose_rate - min_dose) +
      (candidate.design.total_thickness - min_thickness) *
      (candidate.design.total_thickness - min_thickness)
    if distance < best_distance {
      best_distance = distance
      best = candidate
    }
    i = i + 1
  }
  Some(best)
}

///|
/// Returns a robust optimization report with a knee selection.
pub fn optimization_report_with_knee(
  candidates : Array[OptimizationCandidate],
  objective : DesignObjective,
  iterations : Int,
) -> OptimizationReport {
  let base = optimization_report(
    candidates,
    objective,
    iterations,
    candidates.length() > 0,
  )
  {
    ..base,
    selected: select_knee_candidate(candidates),
    converged: candidates.length() > 0,
  }
}

///|
/// Returns a compact candidate ledger for release artifacts.
pub fn candidate_ledger(
  candidates : Array[OptimizationCandidate],
) -> Array[String] {
  let ordered = sort_candidates_by_score(candidates)
  let lines = []
  let mut i = 0
  while i < ordered.length() {
    let candidate = ordered[i]
    lines.push(
      i.to_string() +
      ":thickness=" +
      candidate.design.total_thickness.to_string() +
      ":mass=" +
      candidate.mass_grams.to_string() +
      ":dose=" +
      candidate.dose_rate.to_string() +
      ":feasible=" +
      candidate.feasible.to_string(),
    )
    i = i + 1
  }
  lines
}

///|
/// Computes a design-space sensitivity by perturbing every layer.
pub fn design_thickness_sensitivity(
  design : ShieldingDesign,
  energy_mev : Double,
  relative_step : Double,
) -> Array[SensitivityPoint] {
  let baseline = design.transmission
  let result = []
  let mut i = 0
  while i < design.layers.length() {
    let layers = design.layers.copy()
    let original = layers[i].thickness
    let step = original.max(1.0e-6) * relative_step.abs()
    layers[i] = { ..layers[i], thickness: original + step }
    let response = LayerStack::from_layers(layers).analytic_transmission(
      energy_mev,
    )
    result.push({
      parameter: "layer-" + i.to_string(),
      baseline: original,
      perturbed: original + step,
      response_baseline: baseline,
      response_perturbed: response,
      derivative: finite_difference_sensitivity(baseline, response, step),
      relative_sensitivity: safe_ratio(response - baseline, baseline),
    })
    i = i + 1
  }
  result
}

///|
/// Produces a compact optimization workflow summary.
pub fn optimization_workflow_summary(report : OptimizationReport) -> String {
  "iterations=" +
  report.iterations.to_string() +
  ",candidates=" +
  report.candidates.length().to_string() +
  ",pareto=" +
  report.pareto_front.length().to_string() +
  ",converged=" +
  report.converged.to_string()
}
