//! Sequential Metropolis sweeps with replacement on the periodic square lattice.
use crate::common::*;

staged_math::compute::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        temperature: Real,
        field: Real,
        warmup: usize,
        sweeps: usize,
        replica: usize,
        exact: bool,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (4..=512).contains(&self.n)
                && self.temperature > 0.
                && self.field.is_finite()
                && self.sweeps >= 64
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
