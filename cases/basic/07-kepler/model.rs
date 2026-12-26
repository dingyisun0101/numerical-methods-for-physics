//! Kepler motion in reduced coordinates, with mu = 1.
use crate::common::*;
use staged_physics::splitting::{drift, kick};
inputs! {
    axis: Real,
    e: Real,
    step: Real,
    steps: usize,
    method: String,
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

// The same algorithm is compiled for each representation supported by the suite.
real_module! {
    mod simulation {
        use super::super::*;
        type Points = crate::common::Points<Real>;
        type Data = crate::common::Measurements<Real>;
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
