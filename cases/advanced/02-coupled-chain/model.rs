//! Unit spacing, mass and spring constant on a periodic chain.
use crate::common::*;

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings<R = Input> {
    n: usize,
    step: R,
    steps: usize,
    stride: usize,
    /// Include a pulse from every possible source site in the same update.
    #[serde(default)]
    translated_pulses: bool,
}

impl Settings {
    fn resolve<R: Binary>(&self) -> Result<Settings<R>> {
        Ok(Settings {
            n: self.n,
            step: convert("step", self.step)?,
            steps: self.steps,
            stride: self.stride,
            translated_pulses: self.translated_pulses,
        })
    }

    pub fn validate(&self) -> Result<()> {
        require(
            (16..=512).contains(&self.n)
                && self.n.is_multiple_of(4)
                && self.step > 0.
                && self.step < 1.
                && self.stride > 0
                && self.steps / self.stride >= 16
                && self.steps.is_multiple_of(self.stride),
            "invalid chain resolution",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::analyze;
