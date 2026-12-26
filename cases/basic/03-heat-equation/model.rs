//! Periodic heat equation. The discrete Fourier basis diagonalizes the cyclic solve.
use crate::common::*;
inputs! {
    n: usize,
    length: Real,
    ratio: Real,
    mode: usize,
    steps: usize,
    method: String,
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

// The same algorithm is compiled for each representation supported by the suite.
real_module! {
    mod simulation {
        use super::super::*;
        type Points = crate::common::Points<Real>;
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
