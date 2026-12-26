//! Kepler motion in reduced coordinates, with mu = 1.
use crate::common::*;
use staged_physics::splitting::{drift, kick};

staged_math::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        axis: Real,
        e: Real,
        step: Real,
        steps: usize,
        method: String,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            self.axis > 0.
                && (0.0..1.).contains(&self.e)
                && self.step > 0.
                && self.steps >= 100
                && matches!(self.method.as_str(), "verlet" | "symplectic"),
            "invalid orbit",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let p = power(
        rows.iter()
            .filter(|r| r.values.contains_key("period") && r["verlet"] == 1.)
            .map(|r| (r["measured_axis"], r["period"])),
    );
    Ok((
        json!({"period_axis_exponent":p,"reference":1.5}),
        [
            trace(r, "orbit", "x", "y"),
            trace(r, "specific energy", "Time", "Specific energy"),
        ],
    ))
}
