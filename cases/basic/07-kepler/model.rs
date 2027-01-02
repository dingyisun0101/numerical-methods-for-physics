//! Kepler motion in reduced coordinates, with mu = 1.
use crate::common::*;

#[derive(Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "lowercase")]
pub enum Method {
    Verlet,
    Symplectic,
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings<R = Input> {
    axis: R,
    e: R,
    step: R,
    steps: usize,
    method: Method,
}

impl Settings {
    fn resolve<R: Binary>(&self) -> Result<Settings<R>> {
        Ok(Settings {
            axis: convert("axis", self.axis)?,
            e: convert("e", self.e)?,
            step: convert("step", self.step)?,
            steps: self.steps,
            method: self.method,
        })
    }

    pub fn validate(&self) -> Result<()> {
        require(
            self.axis > 0. && (0.0..1.).contains(&self.e) && self.step > 0. && self.steps >= 100,
            "invalid orbit",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::analyze;
