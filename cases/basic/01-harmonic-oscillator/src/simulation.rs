//! Resolve the configured precision once, then bind the step and its observation.
use crate::model::report;
use crate::{Equation, Method, Parameters, Result, Sample};
use staged_physics::{
    Mass, SpringMass, Stiffness,
    compute::{self, CheckpointSchema, Executor, Plan, Run, Simulation, real_module, specialize},
};

real_module! {
    mod motion {
        use super::super::*;

        compute::model! {
            parameters Dynamics {
                origin: Real,
                spring: SpringMass<Real>,
                step: Real,
                method: Method,
            }
            state Phase { position: Real, velocity: Real }
        }

        include!("algorithm.rs");

        pub(crate) fn prepare(fields: Fields, input: Parameters) -> Result<Simulation<Sample>> {
            let p = input.resolve(fields)?;
            let origin = match p.equation {
                Equation::Anchored { rest_length } => {
                    compute::parameter(fields, "rest_length", rest_length)?
                }
                Equation::Displacement => 0.,
            };
            let position = origin + p.amplitude;
            if !position.is_finite() || position == origin {
                return Err("oscillator scales are unresolved in this precision".into());
            }
            let initial = Phase {
                position,
                velocity: 0.,
            };
            let dynamics = Dynamics {
                origin,
                spring: SpringMass::new(Mass(p.mass), Stiffness(p.stiffness))?,
                step: p.step,
                method: p.method,
            };

            // The reference Hamiltonian and clock use the authored scales.
            let observe = move |state: Phase, iteration: u64| {
                let time = iteration as crate::Reporting * input.step;
                let q = report(state.position - origin);
                let v = report(state.velocity);
                let energy = input.energy(q, v);
                Sample { time, q, v, energy }
            };
            Ok(dynamics
                .initialize(initial)
                .evolve("Euler step", advance)
                .manifest(fields, observe)?)
        }
    }
}

/// Immutable description of the moving coordinate and its initial state.
pub struct Oscillator {
    parameters: Parameters,
    /// Prepared program and starting values shared by ordinary and replay runs.
    pub simulation: Simulation<Sample>,
}

impl Oscillator {
    /// Resolve a study for the caller's admitted execution context.
    pub fn resolve(parameters: Parameters, executor: &dyn Executor) -> Result<Self> {
        parameters.validate()?;
        let simulation = specialize!(executor.manifest(), motion, |fields, model| {
            model::prepare(fields, parameters)?
        });
        Ok(Self {
            parameters,
            simulation,
        })
    }

    /// Changing any parameter invalidates a saved orbit, even at the same shape.
    pub fn schema(&self, plan: &Plan) -> Result<CheckpointSchema> {
        let name = format!("oscillator/{}", serde_json::to_string(&self.parameters)?);
        let mut schema = plan.checkpoint_schema(&name, 2)?;
        self.simulation.register(&mut schema)?;
        Ok(schema)
    }
    /// Exclude possible anchor crossings before publishing a new state.
    pub fn check_step(&self, run: &Run) -> Result<()> {
        self.parameters.check_separation(
            run.completed_steps()
                .checked_add(1)
                .ok_or("step counter exhausted")?,
        )
    }
    /// Recover physical time from the completed step count.
    pub fn sample(&self, run: &Run) -> Result<Sample> {
        let sample = self.simulation.sample(run)?;
        if !sample.time.is_finite() || !sample.energy.is_finite() {
            return Err("non-finite time or oscillator energy".into());
        }
        Ok(sample)
    }
}
