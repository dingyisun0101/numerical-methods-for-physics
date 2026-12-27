//! Kepler motion in reduced coordinates, with mu = 1.
use crate::common::*;
use staged_physics::{Motion, TimeStep};

#[derive(Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "lowercase")]
pub enum Method {
    Verlet,
    Symplectic,
}

staged_math::compute::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        axis: Real,
        e: Real,
        step: Real,
        steps: usize,
        method: Method,
    }
}

impl Settings {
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
