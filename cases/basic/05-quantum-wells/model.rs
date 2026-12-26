//! Dirichlet Hamiltonian with an independent complex implicit midpoint solve.
use crate::common::*;

staged_math::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        length: Real,
        height: Real,
        width: Real,
        step: Real,
        steps: usize,
    }
}

impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (12..=512).contains(&self.n)
                && self.length > self.width
                && self.width >= 0.
                && self.height >= 0.
                && self.step > 0.
                && self.steps > 0,
            "invalid well",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let empty = rows.iter().filter(|r| r["height"] == 0.);
    let p = empty
        .clone()
        .next()
        .and_then(|r| power(r.curves["energy ladder"].iter().take(4).copied()));
    let width = power(empty.map(|r| (r["length"], r["energy_1"])));
    Ok((
        json!({"mode_exponent":p,"length_exponent":width,"period_ratio":r["measured_period"]/r["predicted_period"]}),
        [
            (
                "Stationary states",
                "Position",
                "Amplitude",
                vec![
                    ("Even".into(), r.curves["eigenfunction 0"].clone()),
                    ("Odd".into(), r.curves["eigenfunction 1"].clone()),
                ],
            ),
            trace(r, "left probability", "Time", "Probability"),
        ],
    ))
}
