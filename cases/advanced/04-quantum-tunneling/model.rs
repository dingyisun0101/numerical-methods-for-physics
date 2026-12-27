//! Split propagation with a periodic discrete Laplacian and a rectangular barrier.
use crate::common::*;
use staged_math::spectral::{
    self,
    Operation::{Forward, Inverse, Multiply},
};

staged_math::compute::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        dx: Real,
        step: Real,
        steps: usize,
        k: Real,
        sigma: Real,
        width: Real,
        height: Real,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            self.n >= 128
                && self.n.is_multiple_of(2)
                && self.n as Input * self.dx >= 192.
                && self.k > 0.
                && self.k * self.dx < PI
                && self.step > 0.
                && self.steps >= 40
                && self.width >= 0.
                && self.height >= 0.
                && self.sigma > 0.,
            "invalid scattering grid",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::analyze;
