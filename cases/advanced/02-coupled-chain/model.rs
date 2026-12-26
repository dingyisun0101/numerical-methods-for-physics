//! Unit spacing, mass and spring constant on a periodic chain.
use crate::common::*;

staged_math::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        step: Real,
        steps: usize,
        stride: usize,
        /// Include a pulse from every possible source site in the same update.
        #[serde(default)]
        translated_pulses: bool,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (16..=512).contains(&self.n)
                && self.n.is_multiple_of(4)
                && self.step > 0.
                && self.step < 1.
                && self.stride > 0
                && self.steps >= self.stride * 16
                && self.steps.is_multiple_of(self.stride),
            "invalid chain resolution",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = rows.last().unwrap();
    Ok((
        json!({"sound_speed":r["sound_speed"],"group_velocity":r["group_velocity"],"reference_speed":1.0}),
        [
            (
                "Dispersion",
                "Wave number",
                "Angular frequency",
                ["analytic", "spectral peak", "dispersion", "eigenfrequency"]
                    .map(|k| (k.to_owned(), r.curves[k].clone()))
                    .to_vec(),
            ),
            trace(r, "density of states", "Angular frequency", "Density"),
        ],
    ))
}
