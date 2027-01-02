//! Split propagation with a periodic discrete Laplacian and a rectangular barrier.
use crate::common::*;

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings<R = Input> {
    n: usize,
    dx: R,
    step: R,
    steps: usize,
    k: R,
    sigma: R,
    width: R,
    height: R,
}

impl Settings {
    fn resolve<R: Binary>(&self) -> Result<Settings<R>> {
        Ok(Settings {
            n: self.n,
            dx: convert("dx", self.dx)?,
            step: convert("step", self.step)?,
            steps: self.steps,
            k: convert("k", self.k)?,
            sigma: convert("sigma", self.sigma)?,
            width: convert("width", self.width)?,
            height: convert("height", self.height)?,
        })
    }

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
