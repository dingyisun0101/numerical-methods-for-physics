//! Periodic heat equation. The discrete Fourier basis diagonalizes the cyclic solve.
use crate::common::*;

#[derive(Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "lowercase")]
pub enum Method {
    Forward,
    Midpoint,
    Exact,
}

#[derive(Clone, Copy, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Excitation {
    Mode(usize),
    Profile(Profile),
}

#[derive(Clone, Copy, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Profile {
    Pulse,
}

staged_math::compute::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        length: Real,
        ratio: Real,
        mode: Excitation,
        steps: usize,
        method: Method,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (16..=1024).contains(&self.n)
                && self.length > 0.
                && match self.mode {
                    Excitation::Mode(j) => (1..=self.n / 2).contains(&j),
                    Excitation::Profile(_) => true,
                }
                && self.ratio > 0.
                && self.steps >= 4,
            "invalid diffusion study",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::{Comparison, analyze};
