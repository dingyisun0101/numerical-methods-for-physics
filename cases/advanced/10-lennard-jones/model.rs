//! Force-shifted periodic fluid, velocity Verlet and multiple transport origins.
use crate::common::*;

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings<R = Input> {
    cells: usize,
    density: R,
    temperature: R,
    cutoff: R,
    step: R,
    warmup: usize,
    steps: usize,
    replica: usize,
}

impl Settings {
    fn resolve<R: Binary>(&self) -> Result<Settings<R>> {
        Ok(Settings {
            cells: self.cells,
            density: convert("density", self.density)?,
            temperature: convert("temperature", self.temperature)?,
            cutoff: convert("cutoff", self.cutoff)?,
            step: convert("step", self.step)?,
            warmup: self.warmup,
            steps: self.steps,
            replica: self.replica,
        })
    }

    pub fn validate(&self) -> Result<()> {
        require(
            (3..=16).contains(&self.cells)
                && self.density > 0.
                && self.temperature > 0.
                && self.step > 0.
                && self.steps >= 200
                && self
                    .steps
                    .checked_add(self.warmup)
                    .and_then(|steps| steps.checked_mul(self.cells.pow(3)))
                    .is_some()
                && self.cutoff > 0.
                && self.cutoff < self.cells as Input / self.density.cbrt() / 2.,
            "invalid periodic fluid",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::analyze;
