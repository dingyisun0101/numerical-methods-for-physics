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
#[serde(rename_all = "lowercase")]
pub enum Excitation {
    Mode(usize),
    Profile(Profile),
}

#[derive(Clone, Copy, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Profile {
    Pulse,
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings<R = Input> {
    n: usize,
    length: R,
    ratio: R,
    mode: Excitation,
    steps: usize,
    method: Method,
}

impl Settings {
    fn resolve<R: Binary>(&self) -> Result<Settings<R>> {
        Ok(Settings {
            n: self.n,
            length: convert("length", self.length)?,
            ratio: convert("ratio", self.ratio)?,
            mode: self.mode,
            steps: self.steps,
            method: self.method,
        })
    }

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
