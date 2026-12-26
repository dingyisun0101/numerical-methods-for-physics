//! A single atomic update of position and velocity. Only the caller owns the
//! execution grant, so the same declaration runs in a test or a managed study.
use crate::model::report;
use crate::{Equation, Method, Parameters, Result, Sample};
use staged_physics::{
    LinearSpring,
    compute::{CheckpointSchema, Executor, Inputs, Plan, Program, Run, specialize},
};

type Observe = dyn Fn(&Run) -> Result<Sample> + Send + Sync;
type Register = dyn Fn(&mut CheckpointSchema) -> Result<()> + Send + Sync;

/// Immutable description of the moving coordinate and its initial state.
pub struct Oscillator {
    observe: Box<Observe>,
    register: Box<Register>,
    parameters: Parameters,
    pub program: Program,
    pub inputs: Inputs,
}
impl Oscillator {
    /// Use a fixed anchor for radial motion and zero origin for signed motion.
    pub fn resolve(p: Parameters, executor: &dyn Executor) -> Result<Self> {
        p.validate()?;
        let anchor = match p.equation {
            Equation::Anchored { rest_length } => rest_length,
            Equation::Displacement => 0.,
        };
        specialize!(executor.manifest(), |fields, Real| {
            let (origin, mass, step, k, amplitude) = (
                anchor as Real,
                p.mass as Real,
                p.step as Real,
                p.stiffness as Real,
                p.amplitude as Real,
            );
            if ![mass, step, k, amplitude]
                .into_iter()
                .all(|v| v.is_finite() && v > 0.)
                || !(origin + amplitude).is_finite()
                || origin + amplitude == origin
            {
                return Err("oscillator scales are unresolved in this precision".into());
            }
            let spring = LinearSpring::new(k)?;
            let mut state = fields.real([2])?;
            let mut inputs = Inputs::new();
            inputs.bind(&state, [origin + amplitude, 0.])?;
            let update = fields.ordered(&mut state, |mut dst| {
                dst.update("Euler step", move |old, next| {
                    let acceleration = spring.force(old[0] - origin) / mass;
                    next[1] = old[1] + step * acceleration;
                    let velocity = match p.method {
                        Method::Forward => old[1],
                        Method::Symplectic => next[1],
                    };
                    next[0] = old[0] + step * velocity;
                    Ok(())
                })
            })?;
            let reader = state.reader();
            let observe = move |run: &Run| -> Result<Sample> {
                let point = run.observe(reader.field())?;
                let (q, v) = (point[0] - origin, point[1]);
                // The report uses the authored clock and evaluates the reference
                // Hamiltonian on the actual observed coordinates.
                let time = run.completed_steps() as crate::Reporting * p.step;
                let (q, v) = (report(q), report(v));
                let energy = p.energy(q, v);
                if !time.is_finite() || !energy.is_finite() {
                    return Err("non-finite time or oscillator energy".into());
                }
                Ok(Sample { time, q, v, energy })
            };
            let register = move |schema: &mut CheckpointSchema| -> Result<()> {
                schema.field("position-velocity", &state)?;
                Ok(())
            };
            Ok(Self {
                parameters: p,
                observe: Box::new(observe),
                register: Box::new(register),
                inputs,
                program: fields.program().transition(update),
            })
        })
    }
    /// Changing any parameter invalidates a saved orbit, even at the same shape.
    pub fn schema(&self, plan: &Plan) -> Result<CheckpointSchema> {
        let name = format!("oscillator/{}", serde_json::to_string(&self.parameters)?);
        let mut schema = plan.checkpoint_schema(&name, 2)?;
        (self.register)(&mut schema)?;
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
        (self.observe)(run)
    }
}
