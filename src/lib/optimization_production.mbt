// Production shielding design scoring, constraints, and Pareto selection.

///|
/// Computes a design's mass under a beam footprint.
pub fn candidate_mass(
  design : ShieldingDesign,
  beam_area_cm2 : Double,
) -> Double {
  design_mass_grams(design, beam_area_cm2)
}

///|
/// Computes a simple material and thickness cost index.
pub fn candidate_cost(
  design : ShieldingDesign,
  beam_area_cm2 : Double,
  material_cost_index : Double,
) -> Double {
  candidate_mass(design, beam_area_cm2) * material_cost_index.max(0.0)
}

///|
/// Computes a normalized score for a candidate design objective.
pub fn objective_score(
  design : ShieldingDesign,
  objective : DesignObjective,
  beam_area_cm2 : Double,
  material_cost_index : Double,
  dose_rate : Double,
) -> Double {
  let mass = candidate_mass(design, beam_area_cm2)
  let cost = candidate_cost(design, beam_area_cm2, material_cost_index)
  match objective {
    DesignObjective::MinimizeThickness => design.total_thickness
    DesignObjective::MinimizeMass => mass
    DesignObjective::MinimizeCost => cost
    DesignObjective::MinimizeDose => dose_rate.max(0.0)
    DesignObjective::Balanced =>
      design.total_thickness + 0.001 * mass + cost * 0.01 + dose_rate.max(0.0)
  }
}

///|
/// Tests a design against all configured constraints.
pub fn design_satisfies_constraints(
  design : ShieldingDesign,
  constraints : Array[DesignConstraint],
  beam_area_cm2 : Double,
) -> Bool {
  let mass = candidate_mass(design, beam_area_cm2)
  let areal = design_areal_density(design)
  let mut valid = true
  let mut i = 0
  while i < constraints.length() {
    match constraints[i] {
      DesignConstraint::MaximumThickness(limit) =>
        valid = valid && design.total_thickness <= limit
      DesignConstraint::MaximumMass(limit) => valid = valid && mass <= limit
      DesignConstraint::MaximumArealDensity(limit) =>
        valid = valid && areal <= limit
      DesignConstraint::TargetTransmission(target) =>
        valid = valid && design.transmission <= design_target(target)
      DesignConstraint::MinimumTransmission(limit) =>
        valid = valid && design.transmission >= design_target(limit)
    }
    i = i + 1
  }
  valid
}

///|
/// Converts a design into a scored optimization candidate.
pub fn make_optimization_candidate(
  design : ShieldingDesign,
  objective : DesignObjective,
  constraints : Array[DesignConstraint],
  beam_area_cm2 : Double,
  material_cost_index : Double,
  dose_rate : Double,
) -> OptimizationCandidate {
  let feasible = design_satisfies_constraints(
    design, constraints, beam_area_cm2,
  )
  let score = if feasible {
    objective_score(
      design, objective, beam_area_cm2, material_cost_index, dose_rate,
    )
  } else {
    1.0e300
  }
  {
    design,
    mass_grams: candidate_mass(design, beam_area_cm2),
    cost_index: candidate_cost(design, beam_area_cm2, material_cost_index),
    dose_rate,
    score,
    feasible,
  }
}

///|
/// Returns whether one candidate dominates another on mass, cost, and dose.
pub fn candidate_dominates(
  first : OptimizationCandidate,
  second : OptimizationCandidate,
) -> Bool {
  if !first.feasible {
    false
  } else {
    let no_worse = first.mass_grams <= second.mass_grams &&
      first.cost_index <= second.cost_index &&
      first.dose_rate <= second.dose_rate
    let strictly_better = first.mass_grams < second.mass_grams ||
      first.cost_index < second.cost_index ||
      first.dose_rate < second.dose_rate
    no_worse && strictly_better
  }
}

///|
/// Computes the non-dominated Pareto front in input order.
pub fn pareto_front(
  candidates : Array[OptimizationCandidate],
) -> Array[OptimizationCandidate] {
  let result = []
  let mut i = 0
  while i < candidates.length() {
    let candidate = candidates[i]
    let mut dominated = !candidate.feasible
    let mut j = 0
    while j < candidates.length() && !dominated {
      if i != j && candidate_dominates(candidates[j], candidate) {
        dominated = true
      }
      j = j + 1
    }
    if !dominated {
      result.push(candidate)
    }
    i = i + 1
  }
  result
}

///|
/// Selects the feasible candidate with the minimum objective score.
pub fn select_best_candidate(
  candidates : Array[OptimizationCandidate],
) -> OptimizationCandidate? {
  let mut best : OptimizationCandidate? = None
  let mut i = 0
  while i < candidates.length() {
    let candidate = candidates[i]
    if candidate.feasible {
      match best {
        None => best = Some(candidate)
        Some(current) =>
          if candidate.score < current.score {
            best = Some(candidate)
          }
      }
    }
    i = i + 1
  }
  best
}

///|
/// Builds a complete optimization report from candidates.
pub fn optimization_report(
  candidates : Array[OptimizationCandidate],
  objective : DesignObjective,
  iterations : Int,
  converged : Bool,
) -> OptimizationReport {
  {
    candidates,
    pareto_front: pareto_front(candidates),
    selected: select_best_candidate(candidates),
    objective,
    iterations: iterations.max(0),
    converged,
  }
}

///|
/// Searches a one-material thickness grid with production constraints.
pub fn optimize_single_material(
  material : Material,
  energy_mev : Double,
  target_transmission : Double,
  maximum_thickness : Double,
  step : Double,
  objective : DesignObjective,
  constraints : Array[DesignConstraint],
  beam_area_cm2 : Double,
  material_cost_index : Double,
) -> OptimizationReport {
  let designs = evaluate_material_grid(
    material, energy_mev, target_transmission, maximum_thickness, step,
  )
  let candidates = []
  let mut i = 0
  while i < designs.length() {
    candidates.push(
      make_optimization_candidate(
        designs[i],
        objective,
        constraints,
        beam_area_cm2,
        material_cost_index,
        0.0,
      ),
    )
    i = i + 1
  }
  optimization_report(
    candidates,
    objective,
    designs.length(),
    select_best_candidate(candidates) is Some(_),
  )
}

///|
/// Searches a two-material thickness grid with production constraints.
pub fn optimize_two_material(
  first : Material,
  second : Material,
  energy_mev : Double,
  target_transmission : Double,
  maximum_first : Double,
  maximum_second : Double,
  step : Double,
  objective : DesignObjective,
  constraints : Array[DesignConstraint],
  beam_area_cm2 : Double,
  first_cost_index : Double,
  second_cost_index : Double,
) -> OptimizationReport {
  let designs = evaluate_two_material_grid(
    first, second, energy_mev, target_transmission, maximum_first, maximum_second,
    step,
  )
  let candidates = []
  let mut i = 0
  while i < designs.length() {
    let cost = if designs[i].layers.length() >= 2 {
      (first_cost_index + second_cost_index) * 0.5
    } else {
      first_cost_index
    }
    candidates.push(
      make_optimization_candidate(
        designs[i],
        objective,
        constraints,
        beam_area_cm2,
        cost,
        0.0,
      ),
    )
    i = i + 1
  }
  optimization_report(
    candidates,
    objective,
    designs.length(),
    select_best_candidate(candidates) is Some(_),
  )
}

///|
/// Computes the score of a candidate with a dose penalty.
pub fn dose_penalized_score(
  candidate : OptimizationCandidate,
  target_dose_rate : Double,
  penalty : Double,
) -> Double {
  let excess = (candidate.dose_rate - target_dose_rate).max(0.0)
  candidate.score + penalty.max(0.0) * excess * excess
}

///|
/// Selects a candidate after applying a dose penalty.
pub fn select_dose_safe_candidate(
  candidates : Array[OptimizationCandidate],
  target_dose_rate : Double,
  penalty : Double,
) -> OptimizationCandidate? {
  let mut best : OptimizationCandidate? = None
  let mut score = 1.0e300
  let mut i = 0
  while i < candidates.length() {
    if candidates[i].feasible {
      let candidate_score = dose_penalized_score(
        candidates[i],
        target_dose_rate,
        penalty,
      )
      if candidate_score < score {
        score = candidate_score
        best = Some(candidates[i])
      }
    }
    i = i + 1
  }
  best
}

///|
/// Returns a candidate array sorted by score using stable selection.
pub fn sort_candidates_by_score(
  candidates : Array[OptimizationCandidate],
) -> Array[OptimizationCandidate] {
  let remaining = candidates.copy()
  let result = []
  while remaining.length() > 0 {
    let mut best_index = 0
    let mut best_score = remaining[0].score
    let mut i = 1
    while i < remaining.length() {
      if remaining[i].score < best_score {
        best_index = i
        best_score = remaining[i].score
      }
      i = i + 1
    }
    result.push(remaining[best_index])
    let _ = remaining.remove(best_index)
  }
  result
}

///|
/// Computes a weighted engineering score from normalized metrics.
pub fn weighted_design_score(
  thickness : Double,
  mass : Double,
  dose : Double,
  weights : (Double, Double, Double),
) -> Double {
  thickness.max(0.0) * weights.0.max(0.0) +
  mass.max(0.0) * weights.1.max(0.0) +
  dose.max(0.0) * weights.2.max(0.0)
}

///|
/// Estimates the cost of a shielding design from layer material prices.
pub fn layered_cost_index(
  layers : Array[ShieldingLayer],
  beam_area_cm2 : Double,
  material_costs : Array[Double],
) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < layers.length() {
    let cost = if i < material_costs.length() {
      material_costs[i].max(0.0)
    } else {
      1.0
    }
    total = total + layer_mass_grams(layers[i], beam_area_cm2) * cost
    i = i + 1
  }
  total
}

///|
/// Returns a Pareto front ordered by increasing mass.
pub fn pareto_by_mass(
  front : Array[OptimizationCandidate],
) -> Array[OptimizationCandidate] {
  let result = front.copy()
  let mut i = 0
  while i < result.length() {
    let mut best = i
    let mut j = i + 1
    while j < result.length() {
      if result[j].mass_grams < result[best].mass_grams {
        best = j
      }
      j = j + 1
    }
    let temporary = result[i]
    result[i] = result[best]
    result[best] = temporary
    i = i + 1
  }
  result
}

///|
/// Returns a robust target by applying a relative design margin.
pub fn robust_transmission_target(
  target : Double,
  relative_margin : Double,
) -> Double {
  design_target(target) * (1.0 - clamp_double(relative_margin, 0.0, 0.99))
}

///|
/// Adds a safety margin to a maximum thickness constraint.
pub fn conservative_thickness_limit(
  limit : Double,
  relative_margin : Double,
) -> Double {
  limit.max(0.0) * (1.0 - clamp_double(relative_margin, 0.0, 0.99))
}

///|
/// Returns the thickness interval around a nominal value.
pub fn thickness_uncertainty_interval(
  nominal : Double,
  relative_sigma : Double,
  confidence : Double,
) -> (Double, Double) {
  let delta = nominal.max(0.0) * relative_sigma.abs() * confidence.abs()
  ((nominal - delta).max(0.0), nominal + delta)
}

///|
/// Builds candidate designs from a supplied energy grid.
pub fn energy_robust_candidates(
  material : Material,
  energies : Array[Double],
  thickness : Double,
  target : Double,
  objective : DesignObjective,
  constraints : Array[DesignConstraint],
  beam_area_cm2 : Double,
) -> Array[OptimizationCandidate] {
  let designs = material_energy_designs(material, energies, thickness, target)
  let result = []
  let mut i = 0
  while i < designs.length() {
    result.push(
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
  result
}

///|
/// Selects a candidate that is feasible at every sampled energy.
pub fn select_energy_robust_design(
  candidates : Array[OptimizationCandidate],
) -> OptimizationCandidate? {
  let feasible = []
  let mut i = 0
  while i < candidates.length() {
    if candidates[i].feasible {
      feasible.push(candidates[i])
    }
    i = i + 1
  }
  select_best_candidate(feasible)
}

///|
/// Returns the number of feasible candidates in a report.
pub fn feasible_candidate_count(report : OptimizationReport) -> Int {
  let mut count = 0
  let mut i = 0
  while i < report.candidates.length() {
    if report.candidates[i].feasible {
      count = count + 1
    }
    i = i + 1
  }
  count
}

///|
/// Returns a compact optimizer summary for logs.
pub fn optimization_summary(report : OptimizationReport) -> String {
  "candidates=" +
  report.candidates.length().to_string() +
  ",pareto=" +
  report.pareto_front.length().to_string() +
  ",feasible=" +
  feasible_candidate_count(report).to_string() +
  ",converged=" +
  report.converged.to_string()
}
