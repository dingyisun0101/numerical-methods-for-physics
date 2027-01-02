//! Sequential Metropolis sweeps with replacement on the periodic square lattice.
use crate::common::*;

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings<R = Input> {
    n: usize,
    temperature: R,
    field: R,
    warmup: usize,
    sweeps: usize,
    replica: usize,
    exact: bool,
}

impl Settings {
    fn resolve<R: Binary>(&self) -> Result<Settings<R>> {
        Ok(Settings {
            n: self.n,
            temperature: convert("temperature", self.temperature)?,
            field: convert("field", self.field)?,
            warmup: self.warmup,
            sweeps: self.sweeps,
            replica: self.replica,
            exact: self.exact,
        })
    }

    pub fn validate(&self) -> Result<()> {
        require(
            (4..=512).contains(&self.n)
                && self.temperature > 0.
                && self.field.is_finite()
                && self.sweeps >= 64
                && (self.exact || self.warmup.checked_add(self.sweeps).is_some())
                && (!self.exact || self.n == 4),
            "invalid Ising ensemble",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::analyze;
