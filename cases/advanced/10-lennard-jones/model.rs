//! Force-shifted periodic fluid, velocity Verlet and multiple transport origins.
use crate::common::*;
use staged_math::{CoordinateSpace, PairBuffer, PairMode};
use staged_physics::splitting::{drift, kick};

staged_math::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        cells: usize,
        density: Real,
        temperature: Real,
        cutoff: Real,
        step: Real,
        warmup: usize,
        steps: usize,
        replica: usize,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (3..=16).contains(&self.cells)
                && self.density > 0.
                && self.temperature > 0.
                && self.step > 0.
                && self.steps >= 200
                && self.cutoff > 0.
                && self.cutoff < self.cells as Input / self.density.cbrt() / 2.,
            "invalid periodic fluid",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    Ok((
        json!({"replicates":replicates(rows,&["density","target_temperature","N","step","cutoff","steps"],&["pressure","kinetic_temperature","D_msd","D_gk","late_power"]),"interpretation":"finite-window estimates"}),
        [
            trace(r, "radial distribution", "Distance", "g(r)"),
            trace(r, "MSD", "Lag", "Mean squared displacement"),
        ],
    ))
}
