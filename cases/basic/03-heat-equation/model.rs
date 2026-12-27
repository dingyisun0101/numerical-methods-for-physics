//! Periodic heat equation. The discrete Fourier basis diagonalizes the cyclic solve.
use crate::common::*;

staged_math::compute::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        length: Real,
        ratio: Real,
        mode: usize,
        steps: usize,
        method: String,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (16..=1024).contains(&self.n)
                && self.length > 0.
                && self.mode <= self.n / 2
                && self.ratio > 0.
                && self.steps >= 4
                && matches!(self.method.as_str(), "forward" | "midpoint" | "exact"),
            "invalid diffusion study",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::analyze;
