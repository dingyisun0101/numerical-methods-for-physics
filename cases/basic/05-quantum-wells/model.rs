//! Dirichlet Hamiltonian with an independent complex implicit midpoint solve.
use crate::common::*;

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings<R = Input> {
    n: usize,
    length: R,
    height: R,
    width: R,
    step: R,
    steps: usize,
}

impl Settings {
    fn resolve<R: Binary>(&self) -> Result<Settings<R>> {
        Ok(Settings {
            n: self.n,
            length: convert("length", self.length)?,
            height: convert("height", self.height)?,
            width: convert("width", self.width)?,
            step: convert("step", self.step)?,
            steps: self.steps,
        })
    }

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
