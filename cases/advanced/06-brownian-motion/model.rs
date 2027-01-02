//! Separate equilibrium and cold-start Langevin ensembles. Unit mass and Boltzmann constant.
use crate::common::*;

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings<R = Input> {
    n: usize,
    steps: usize,
    step: R,
    gamma: R,
    temperature: R,
    replica: usize,
}

impl Settings {
    fn resolve<R: Binary>(&self) -> Result<Settings<R>> {
        Ok(Settings {
            n: self.n,
            steps: self.steps,
            step: convert("step", self.step)?,
            gamma: convert("gamma", self.gamma)?,
            temperature: convert("temperature", self.temperature)?,
            replica: self.replica,
        })
    }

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
