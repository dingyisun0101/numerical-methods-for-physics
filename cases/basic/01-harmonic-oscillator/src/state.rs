//! Build a retained plan once. Only observations cross the staged-state boundary.
use crate::{Equation, Method, Parameters, Result, Sample, StateCheckpoint};
use staged_physics::prelude::*;

/// Independent resident trajectory with immutable settings and observation handles.
pub struct Oscillator {
    /// Sole numerical state owner.
    run: StateProgramInstance,
    /// Coordinates and velocity handles bound to this trajectory.
    particles: Particles,
    /// Controls the domain guard, time units and energy projection.
    parameters: Parameters,
}

impl Oscillator {
    /// Initialize after admission. The physical clock and iteration start at zero.
    pub fn start(p: Parameters, context: &ExecutionContext) -> Result<Self> {
        Self::build(p, context, None)
    }

    /// Restore into an independent instance of the same equations and parameter set.
    pub fn restore(
        p: Parameters,
        context: &ExecutionContext,
        saved: &StateCheckpoint,
    ) -> Result<Self> {
        Self::build(p, context, Some(saved))
    }

    /// Bump the revision if the force, update order or retained owners change.
    fn revision(p: Parameters) -> Result<String> {
        Ok(format!("oscillator-v1:{}", serde_json::to_string(&p)?))
    }

    /// Capture the step counter and all retained numerical owners.
    pub fn checkpoint(&self) -> Result<StateCheckpoint> {
        Ok(self.run.checkpoint(Self::revision(self.parameters)?)?)
    }

    fn build(
        p: Parameters,
        context: &ExecutionContext,
        saved: Option<&StateCheckpoint>,
    ) -> Result<Self> {
        p.validate()?;
        let mut dt = Scalar::declare()?;
        dt.with_initializer(p.step)?;
        let scheme = match p.method {
            Method::Forward => EulerScheme::Explicit,
            Method::Symplectic => EulerScheme::SemiImplicit,
        };
        let mut clock = Clock::declare()?;
        clock.time_mut().with_initializer(0.0_f64)?;
        clock.transitions_mut().with_initializer(0_u64)?;
        let (xs, rigid, masses) = match p.equation {
            Equation::Anchored { rest_length: l } => (
                vec![0., l + p.amplitude],
                vec![true, false],
                vec![0., 1. / p.mass],
            ),
            Equation::Displacement => (vec![p.amplitude], vec![false], vec![1. / p.mass]),
        };
        let mut particles =
            Particles::declare(Axis::with_length(xs.len())?, Axis::with_labels(["x"])?)?
                .with_representation::<f64>()?;
        particles.positions_mut().with_initializer(xs)?;
        particles.velocities_mut().with_initializer(zeros())?;
        particles.accelerations_mut().with_initializer(zeros())?;
        particles.inverse_masses_mut().with_initializer(masses)?;
        particles.alive_mut().with_initializer(constant(true))?;
        particles.rigid_mut().with_initializer(rigid)?;
        let transition = match p.equation {
            Equation::Anchored { rest_length } => {
                let mut spring = SpringNetwork::declare(
                    particles.particle_axis().clone(),
                    Axis::with_length(1)?,
                )?;
                spring
                    .endpoint_ordinals_mut()
                    .with_initializer(vec![0_u8, 1])?;
                spring.stiffness_mut().with_initializer(vec![p.stiffness])?;
                spring
                    .rest_length_mut()
                    .with_initializer(vec![rest_length])?;
                spring.active_mut().with_initializer(constant(true))?;
                spring.structural_mut().with_initializer(constant(true))?;
                spring.window_mut().with_initializer(constant(false))?;
                spring.minimum_mut().with_initializer(zeros())?;
                spring.maximum_mut().with_initializer(zeros())?;
                ParticleDynamics::declare(scheme).transition(
                    &mut particles,
                    &spring,
                    None,
                    &mut clock,
                    &dt,
                )?
            }
            Equation::Displacement => {
                // No radial distance in this model. An oscillation may pass through q=0.
                let mut coefficient = Scalar::declare()?;
                coefficient.with_initializer(-p.stiffness / p.mass)?;
                let position = particles.positions().clone();
                let force = (&position)
                    .scalar_multiplication(&coefficient)
                    .write_result_to(particles.accelerations_mut())?;
                let update = Euler::declare(scheme).advance(&mut particles, &dt)?;
                UpdatePlan::ordered((force, update, advance_clock(&mut clock, &dt)?))
                    .retain(&coefficient)
            }
        };
        let plan = transition.prepare(context)?;
        let run = match saved {
            Some(saved) => plan.instantiate_from_checkpoint(saved, &Self::revision(p)?)?,
            None => plan.instantiate()?,
        };
        Ok(Self {
            run,
            particles,
            parameters: p,
        })
    }

    /// Completed numerical transitions, independent of observation cadence.
    pub fn iteration(&self) -> u64 {
        self.run.completed_steps()
    }

    /// Check the radial domain before executing a complete transition.
    pub fn advance(&mut self) -> Result<()> {
        self.parameters.check_separation(
            self.iteration()
                .checked_add(1)
                .ok_or("step counter exhausted")?,
        )?;
        Ok(self.run.execute()?)
    }

    /// Return the moving particle only. Recover time from the exact step count.
    pub fn sample(&self) -> Result<Sample> {
        let (moving, origin) = match self.parameters.equation {
            Equation::Displacement => (0, 0.),
            Equation::Anchored { rest_length } => (1, rest_length),
        };
        let q = self
            .run
            .observe(self.particles.positions())?
            .native_values::<f64>()?[moving]
            - origin;
        let v = self
            .run
            .observe(self.particles.velocities())?
            .native_values::<f64>()?[moving];
        let time = self.iteration() as f64 * self.parameters.step;
        let energy = self.parameters.energy(q, v);
        if !time.is_finite() || !energy.is_finite() {
            return Err("non-finite time or oscillator energy".into());
        }
        Ok(Sample { time, q, v, energy })
    }
}
