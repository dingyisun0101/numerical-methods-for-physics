//! Periodic heat equation. The discrete Fourier basis diagonalizes the cyclic solve.
use crate::common::*;

staged_math::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        length: Real,
        ratio: Real,
        mode: usize,
        steps: usize,
        method: String,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (16..=1024).contains(&self.n)
                && self.length > 0.
                && self.mode <= self.n / 2
                && self.ratio > 0.
                && self.steps >= 4
                && matches!(self.method.as_str(), "forward" | "midpoint" | "exact"),
            "invalid diffusion study",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

pub fn analyze(rows: &[Data]) -> Analysis {
    let law = |cap: Input| {
        power(
            rows.iter()
                .filter(|r| r["q"] <= cap)
                .map(|r| (r["q"], r["rate"])),
        )
    };
    let first = &rows[0];
    let signal = if rows.len() == 3
        && rows
            .iter()
            .all(|r| r["h"] == first["h"] && r["q"] == first["q"] && r["dx"] == first["dx"])
    {
        (
            "Cooling",
            "Time",
            "Contrast",
            rows.iter()
                .map(|r| (format!("D = {:.6}", r["D"]), r.curves["signal"].clone()))
                .collect(),
        )
    } else {
        trace(
            first,
            "signal",
            "Time",
            if first["q"] == 0. {
                "Variance"
            } else {
                "Contrast"
            },
        )
    };
    Ok((
        json!({"dynamic_exponent":law(10.),"low_q_exponent":law(1.3),"diffusivity":rows.iter().map(|r|r["D"]).collect::<Vec<_>>()}),
        [
            signal,
            trace(
                first,
                "temperature step 0",
                "Position",
                "Initial temperature",
            ),
        ],
    ))
}
