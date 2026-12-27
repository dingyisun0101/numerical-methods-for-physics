//! Dirichlet Hamiltonian with an independent complex implicit midpoint solve.
use crate::common::*;

staged_math::compute::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        length: Real,
        height: Real,
        width: Real,
        step: Real,
        steps: usize,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (12..=512).contains(&self.n)
                && self.length > self.width
                && self.width >= 0.
                && self.height >= 0.
                && self.step > 0.
                && self.steps > 0,
            "invalid well",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::analyze;
