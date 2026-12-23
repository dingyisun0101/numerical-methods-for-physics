//! Typed observation streams for the independent oscillator library.
use crate::backend::{self, Usage};
use harmonic_oscillator::{Oscillator, Parameters, StateCheckpoint};
use scientific_workflow::{
    ComputeRequirement, InitializationContext, UnitResult,
    simulation::{Measurement, RunningSimulation, Simulation},
    state::{StateSchemaProvider, StateTime},
};
use serde::{Deserialize, Serialize};
use staged_physics::prelude::{ExecutionContext, ExecutionReport};

/// A validated scientific definition, without a numerical allocation.
struct Spring(Definition);

#[derive(Deserialize)]
struct Definition {
    #[serde(flatten)]
    parameters: Parameters,
    checkpoint_at: Option<u64>,
}

/// Retain the actual restart point with the evidence of the continuation check.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Restart {
    pub checkpoint: StateCheckpoint,
    pub verified_steps: u64,
}

/// The model is the only owner of evolving scientific state.
struct Running {
    /// Immutable settings to label each series in a local sweep.
    parameters: Parameters,
    /// Staged oscillator.
    model: Oscillator,
    checkpoint_at: Option<u64>,
    replay: Option<(Oscillator, Restart)>,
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restart: Option<Restart>,
}

#[scientific_workflow::simulation("harmonic-oscillator")]
impl Simulation for Spring {
    type Parameters = Definition;
    type Running = Running;
    const COMPUTE: ComputeRequirement = backend::REQUIREMENT;

    fn observation_schema() -> StateSchemaProvider {
        StateSchemaProvider::new(
            "oscillator.v1",
            br#"{"fields":[{"name":"trajectory"},{"name":"conditions"}]}"#,
        )
    }
    fn define(p: Definition) -> UnitResult<Self> {
        p.parameters.validate()?;
        if p.checkpoint_at == Some(0) {
            return Err("checkpoint must follow a transition".into());
        }
        Ok(Self(p))
    }
    fn start(self, init: &InitializationContext) -> UnitResult<Running> {
        let context = backend::admit(init)?;
        let model = Oscillator::start(self.0.parameters, &context)?;
        let baseline = context.report();
        Ok(Running {
            parameters: self.0.parameters,
            checkpoint_at: self.0.checkpoint_at,
            replay: None,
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
        self.model.advance()?;
        if self.checkpoint_at == Some(self.model.iteration()) {
            let bytes = serde_json::to_vec(&self.model.checkpoint()?)?;
            let checkpoint = serde_json::from_slice(&bytes)?;
            let restored = Oscillator::restore(self.parameters, &self.context, &checkpoint)?;
            self.replay = Some((
                restored,
                Restart {
                    checkpoint,
                    verified_steps: 0,
                },
            ));
        } else if let Some((restored, restart)) = &mut self.replay {
            restored.advance()?;
            restart.verified_steps += 1;
        }
        if let Some((restored, _)) = &self.replay {
            let bits = |model: &Oscillator| -> UnitResult<_> {
                let s = model.sample()?;
                Ok([s.time, s.q, s.v, s.energy].map(f64::to_bits))
            };
            if restored.iteration() != self.model.iteration()
                || bits(restored)? != bits(&self.model)?
            {
                return Err("oscillator restart diverged from continuous trajectory".into());
            }
        }
        Ok(())
    }
    fn observe(&self, name: &str) -> UnitResult<Measurement> {
        match name {
            "trajectory" => Ok(Measurement::new(self.model.sample()?)),
            "conditions" => Ok(Measurement::new(Conditions {
                parameters: self.parameters,
                restart: self.replay.as_ref().map(|(_, restart)| restart.clone()),
                usage: Usage::since(&self.baseline, self.context.report()),
            })),
            _ => Err(format!("unknown oscillator measurement {name}").into()),
        }
    }
}
