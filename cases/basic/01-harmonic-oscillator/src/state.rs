//! A single atomic update of position and velocity. Only the caller owns the
//! execution grant, so the same declaration runs in a test or a managed study.
use crate::{Equation, Method, Parameters, Result, Sample};
use staged_physics::{
    LinearSpring,
    compute::{CheckpointSchema, Field, Inputs, Plan, Program, Run, Transition},
};

/// Immutable description of the moving coordinate and its initial state.
pub struct Oscillator {
    state: Field<f64>,
    parameters: Parameters,
    origin: f64,
    pub program: Program,
    pub inputs: Inputs,
}
impl Oscillator {
    /// Use a fixed anchor for radial motion and zero origin for signed motion.
    pub fn declare(p: Parameters) -> Result<Self> {
        p.validate()?;
        let origin = match p.equation {
            Equation::Anchored { rest_length } => rest_length,
            Equation::Displacement => 0.,
        };
        let spring = LinearSpring::new(p.stiffness)?;
        let mut state = Field::<f64>::new([2])?;
        let mut inputs = Inputs::new();
        inputs.bind(&state, [origin + p.amplitude, 0.])?;
        let step = Transition::ordered(&mut state, |mut dst| {
            dst.update("Euler step", move |old, next| {
                let a = spring.force(old[0] - origin) / p.mass;
                next[1] = old[1] + p.step * a;
                let v = match p.method {
                    Method::Forward => old[1],
                    Method::Symplectic => next[1],
                };
                next[0] = old[0] + p.step * v;
                Ok(())
            })
        })?;
        Ok(Self {
            state,
            parameters: p,
            origin,
            inputs,
            program: Program::declare().transition(step),
        })
    }
    /// Changing any parameter invalidates a saved orbit, even at the same shape.
    pub fn schema(&self, plan: &Plan) -> Result<CheckpointSchema> {
        let name = format!("oscillator/{}", serde_json::to_string(&self.parameters)?);
        let mut schema = plan.checkpoint_schema(&name, 2)?;
        schema.field("position-velocity", &self.state)?;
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
        let state = run.observe(&self.state)?;
        let q = state[0] - self.origin;
        let v = state[1];
        let time = run.completed_steps() as f64 * self.parameters.step;
        let energy = self.parameters.energy(q, v);
        if !time.is_finite() || !energy.is_finite() {
            return Err("non-finite time or oscillator energy".into());
        }
        Ok(Sample { time, q, v, energy })
    }
}
