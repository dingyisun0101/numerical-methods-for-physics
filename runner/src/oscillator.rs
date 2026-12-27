//! Typed observation streams for the independent oscillator library.
use crate::backend::{self, Usage};
use harmonic_oscillator::{Oscillator, Parameters};
use scientific_workflow::staged::{ManagedRun, Prepared, compute::CheckpointSchema};
use scientific_workflow::{
    ComputeRequirement, InitializationContext, UnitResult,
    simulation::{Measurement, RunningSimulation, Simulation},
    state::{StateSchemaProvider, StateTime},
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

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
    pub checkpoint: Vec<u8>,
    pub checkpoint_sha256: [u8; 32],
    pub comparison_key: Vec<u8>,
    pub verified_steps: u64,
}

/// The model is the only owner of evolving scientific state.
struct Running {
    design: Option<scientific_workflow::StudyDesign>,
    /// Immutable settings to label each series in a local sweep.
    parameters: Parameters,
    /// Staged oscillator.
    model: Oscillator,
    checkpoint_at: Option<u64>,
    replay: Option<(ManagedRun, Restart)>,
    run: ManagedRun,
    plan: Prepared,
    schema: CheckpointSchema,
    context: scientific_workflow::staged::Context,
}

/// Recorded only at study boundaries, separate from frequent samples.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Conditions {
    #[serde(default)]
    pub design: Option<scientific_workflow::StudyDesign>,
    /// Parameters actually selected for this simulation.
    pub parameters: Parameters,
    /// Execution provenance for the same simulation.
    pub usage: Usage,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restart: Option<Restart>,
}

#[scientific_workflow::simulation("harmonic-oscillator", staged)]
impl Simulation for Spring {
    type Parameters = Definition;
    type Running = Running;
    const COMPUTE: ComputeRequirement = backend::REQUIREMENT;

    fn observation_schema() -> StateSchemaProvider {
        StateSchemaProvider::new(
            "oscillator.v2",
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
        let model = Oscillator::resolve(self.0.parameters, &context)?;
        let plan = context.prepare(&model.simulation.program)?;
        let schema = model.schema(plan.plan())?;
        let run = plan.start(&model.simulation.inputs)?;
        Ok(Running {
            parameters: self.0.parameters,
            design: init.design().cloned(),
            checkpoint_at: self.0.checkpoint_at,
            replay: None,
            model,
            plan,
            run,
            schema,
            context,
        })
    }
}
impl RunningSimulation for Running {
    fn time(&self) -> StateTime {
        StateTime::from_iteration(self.run.run().completed_steps())
    }
    fn advance(&mut self) -> UnitResult {
        self.model.check_step(self.run.run())?;
        self.run.execute_steps(1)?;
        let iteration = self.run.run().completed_steps();
        if self.checkpoint_at == Some(iteration) {
            let checkpoint = self.schema.export(&self.run.run().checkpoint()?)?;
            let restored = self
                .plan
                .start(&self.model.simulation.inputs)?
                .resume(&self.schema.import(&checkpoint)?)?;
            self.replay = Some((
                restored,
                Restart {
                    comparison_key: self.schema.comparison_key(&checkpoint)?,
                    checkpoint_sha256: Sha256::digest(&checkpoint).into(),
                    checkpoint,
                    verified_steps: 0,
                },
            ));
        } else if let Some((restored, restart)) = &mut self.replay {
            restored.execute_steps(1)?;
            restart.verified_steps += 1;
        }
        if let Some((restored, _)) = &self.replay {
            let bits = |model: &ManagedRun| -> UnitResult<_> {
                let s = self.model.sample(model.run())?;
                Ok([s.time, s.q, s.v, s.energy].map(f64::to_bits))
            };
            if restored.run().completed_steps() != iteration || bits(restored)? != bits(&self.run)?
            {
                return Err("oscillator restart diverged from continuous trajectory".into());
            }
        }
        Ok(())
    }
    fn observe(&self, name: &str) -> UnitResult<Measurement> {
        match name {
            "trajectory" => Ok(Measurement::new(self.model.sample(self.run.run())?)),
            "conditions" => Ok(Measurement::new(Conditions {
                parameters: self.parameters,
                design: self.design.clone(),
                restart: self.replay.as_ref().map(|(_, restart)| restart.clone()),
                usage: self.context.report()?,
            })),
            _ => Err(format!("unknown oscillator measurement {name}").into()),
        }
    }
}
