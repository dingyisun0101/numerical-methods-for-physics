//! Separate equilibrium and cold-start Langevin ensembles. Unit mass and Boltzmann constant.
use crate::common::*;
use staged_physics::{FrictionRate, LangevinBath, Mass, ThermalEnergy, TimeStep};

staged_math::compute::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        steps: usize,
        step: Real,
        gamma: Real,
        temperature: Real,
        replica: usize,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            self.n >= 128
                && self.gamma > 0.
                && self.temperature > 0.
                && self.step > 0.
                && self.step * self.gamma <= 0.1
                && self.steps as Input * self.gamma * self.step >= 10.,
            "insufficient transport window",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::{analyze, late_diffusion, short_diffusion};
