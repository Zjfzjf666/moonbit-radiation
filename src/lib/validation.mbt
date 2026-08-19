// Input validation and safety audits for user-facing simulations.

///|
/// Errors returned by checked validation helpers.
pub(all) suberror RadiationInputError {
  EmptyLayerStack
  NegativeThickness(thickness~ : Double)
  NonFiniteEnergy(energy~ : Double)
  NonPositiveEnergy(energy~ : Double)
  NonPositiveHistoryCount(histories~ : Int)
  InvalidBatchCount(batches~ : Int, histories~ : Int)
  InvalidCutoff(cutoff~ : Double)
  InvalidStepLimit(steps~ : Int)
  EmptySpectrum
  InvalidSpectrumProbability
  InvalidDensity(density~ : Double)
} derive(Debug, Eq)

///|
/// Validates a photon energy for cross-section queries.
pub fn validate_energy(energy : Double) -> Unit raise RadiationInputError {
  if energy.is_nan() || energy.is_inf() {
    raise RadiationInputError::NonFiniteEnergy(energy~)
  }
  if energy <= 0.0 {
    raise RadiationInputError::NonPositiveEnergy(energy~)
  }
}

///|
/// Validates one layer's physical parameters.
pub fn validate_layer(layer : ShieldingLayer) -> Unit raise RadiationInputError {
  if layer.thickness < 0.0 {
    raise RadiationInputError::NegativeThickness(thickness=layer.thickness)
  }
  if layer.material.density <= 0.0 || layer.material.density.is_nan() {
    raise RadiationInputError::InvalidDensity(density=layer.material.density)
  }
}

///|
/// Validates an ordered shielding assembly.
pub fn validate_layers(
  layers : Array[ShieldingLayer],
) -> Unit raise RadiationInputError {
  if layers.length() == 0 {
    raise RadiationInputError::EmptyLayerStack
  }
  let mut i = 0
  while i < layers.length() {
    validate_layer(layers[i])
    i = i + 1
  }
}

///|
/// Validates a spectrum before sampling it.
pub fn validate_spectrum(
  spectrum : EnergySpectrum,
) -> Unit raise RadiationInputError {
  if spectrum.lines.length() == 0 || spectrum.total_probability <= 0.0 {
    raise RadiationInputError::EmptySpectrum
  }
  let mut i = 0
  while i < spectrum.lines.length() {
    let line = spectrum.lines[i]
    if line.energy <= 0.0 || line.probability < 0.0 || line.probability.is_nan() {
      raise RadiationInputError::InvalidSpectrumProbability
    }
    i = i + 1
  }
}

///|
/// Validates the options of the extended transport runner.
pub fn validate_transport_options(
  options : TransportOptions,
) -> Unit raise RadiationInputError {
  validate_layers(options.layers)
  validate_spectrum(options.source.spectrum)
  if options.histories <= 0 {
    raise RadiationInputError::NonPositiveHistoryCount(
      histories=options.histories,
    )
  }
  if options.batches <= 0 || options.batches > options.histories {
    raise RadiationInputError::InvalidBatchCount(
      batches=options.batches,
      histories=options.histories,
    )
  }
  if options.energy_cutoff < 0.0 || options.energy_cutoff.is_nan() {
    raise RadiationInputError::InvalidCutoff(cutoff=options.energy_cutoff)
  }
  if options.max_steps <= 0 {
    raise RadiationInputError::InvalidStepLimit(steps=options.max_steps)
  }
}

///|
/// Validates the legacy Monte Carlo configuration.
pub fn validate_mc_config(config : MCConfig) -> Unit raise RadiationInputError {
  validate_layers(config.layers)
  validate_energy(config.source_energy)
  if config.num_histories <= 0 {
    raise RadiationInputError::NonPositiveHistoryCount(
      histories=config.num_histories,
    )
  }
  if config.batch_count <= 0 || config.batch_count > config.num_histories {
    raise RadiationInputError::InvalidBatchCount(
      batches=config.batch_count,
      histories=config.num_histories,
    )
  }
}

///|
/// Builds conservative production defaults for a source and stack.
pub fn TransportOptions::defaults(
  source : SourceConfig,
  layers : Array[ShieldingLayer],
) -> TransportOptions {
  {
    source,
    layers,
    histories: 10000,
    batches: 20,
    seed: 20260819L,
    energy_cutoff: 0.001,
    max_steps: 10000,
    record_histories: false,
    history_limit: 20,
  }
}

///|
/// Checks a legacy result for probability and deposition consistency.
pub fn audit_mc_result(result : MCResult) -> Bool {
  let total = result.transmission_fraction +
    result.absorbed_fraction +
    result.backscatter_fraction
  total >= 0.999999 &&
  total <= 1.000001 &&
  result.transmission_fraction >= 0.0 &&
  result.absorbed_fraction >= 0.0 &&
  result.backscatter_fraction >= 0.0
}

///|
/// Checks an extended result for conservation and valid tally dimensions.
pub fn audit_transport_result(result : TransportResult) -> Bool {
  let total = result.transmitted +
    result.absorbed +
    result.backscattered +
    result.cutoff
  let probability = result.transmission_fraction
  total == result.histories &&
  probability >= 0.0 &&
  probability <= 1.0 &&
  result.energy_deposition.length() == result.interaction_tallies.length()
}
