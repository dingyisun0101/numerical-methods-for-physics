//! Kepler motion in reduced coordinates, with mu = 1.
use crate::common::*;
use staged_physics::splitting::{drift_one, kick_one};

staged_math::compute::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        axis: Real,
        e: Real,
        step: Real,
        steps: usize,
        method: String,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            self.axis > 0.
                && (0.0..1.).contains(&self.e)
                && self.step > 0.
                && self.steps >= 100
                && matches!(self.method.as_str(), "verlet" | "symplectic"),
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
