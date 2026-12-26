//! Dirichlet Hamiltonian with an independent complex implicit midpoint solve.
use crate::common::*;
inputs! {
    n: usize,
    length: Real,
    height: Real,
    width: Real,
    step: Real,
    steps: usize,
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

// The same algorithm is compiled for each representation supported by the suite.
real_module! {
    mod simulation {
        use super::super::*;
        type Complex = crate::common::Complex<Real>;
        type Data = crate::common::Measurements<Real>;
        const PI: Real = crate::common::PI as Real;
        const TAU: Real = crate::common::TAU as Real;
        include!("algorithm.rs");
    }
}

/// Prepare the study once, then export completed diagnostics for analysis.
pub fn solve(s: &Settings, seed: u64, ctx: &dyn Executor) -> Result<Data> {
    specialize!(ctx.manifest(), simulation, |fields, model| {
        let parameters = s.resolve()?;
        model::solve(fields, &parameters, seed, ctx)?.export()
    })
}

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
