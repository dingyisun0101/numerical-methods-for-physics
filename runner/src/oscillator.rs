//! Typed observation streams for the independent oscillator library.
use crate::backend::{self, Usage};
use harmonic_oscillator::{Oscillator, Parameters};
use scientific_workflow::{
    ComputeRequirement, InitializationContext, UnitResult,
    simulation::{Measurement, RunningSimulation, Simulation},
    state::{StateSchemaProvider, StateTime},
};
use serde::{Deserialize, Serialize};
use staged_physics::prelude::{ExecutionContext, ExecutionReport};

/// A validated scientific definition, without a numerical allocation.
struct Spring(Parameters);

/// The model is the only owner of evolving scientific state.
struct Running {
    /// Immutable settings to label each series in a local sweep.
    parameters: Parameters,
    /// Staged oscillator.
    model: Oscillator,
    /// Live resource owner shared by all operations.
    context: ExecutionContext,
    /// Counters immediately after preparation and initialization.
    baseline: ExecutionReport,
}

/// Recorded only at study boundaries, separate from frequent samples.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Conditions {
    /// Parameters actually selected for this simulation.
    pub parameters: Parameters,
    /// Execution provenance for the same simulation.
    pub usage: Usage,
}

#[scientific_workflow::simulation("harmonic-oscillator")]
impl Simulation for Spring {
    type Parameters = Parameters;
    type Running = Running;
    const COMPUTE: ComputeRequirement = backend::REQUIREMENT;

    fn observation_schema() -> StateSchemaProvider {
        StateSchemaProvider::new(
            "oscillator.v1",
            br#"{"fields":[{"name":"trajectory"},{"name":"conditions"}]}"#,
        )
    }
    fn define(p: Parameters) -> UnitResult<Self> {
        p.validate()?;
        Ok(Self(p))
    }
    fn start(self, init: &InitializationContext) -> UnitResult<Running> {
        let context = backend::admit(init)?;
        let model = Oscillator::start(self.0, &context)?;
        let baseline = context.report();
        Ok(Running {
            parameters: self.0,
            model,
            context,
            baseline,
        })
    }
}
impl RunningSimulation for Running {
    fn time(&self) -> StateTime {
        StateTime::from_iteration(self.model.iteration())
    }
    fn advance(&mut self) -> UnitResult {
        self.model.advance()
    }
    fn observe(&self, name: &str) -> UnitResult<Measurement> {
        match name {
            "trajectory" => Ok(Measurement::new(self.model.sample()?)),
            "conditions" => Ok(Measurement::new(Conditions {
                parameters: self.parameters,
                usage: Usage::since(&self.baseline, self.context.report()),
            })),
            _ => Err(format!("unknown oscillator measurement {name}").into()),
        }
    }
}
