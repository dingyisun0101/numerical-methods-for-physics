//! Five-point Dirichlet systems. Unit permittivity and unit voltage difference.
use crate::common::*;
use staged_math::conjugate_gradient;
inputs! {
    n: usize,
    side: Real,
    gap: Real,
    width: Real,
    tolerance: Real,
    geometry: String,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        let aligned = |v: Input| {
            let i = v * self.n as Input / (2. * self.side);
            (i - i.round()).abs() < 1e-9
        };
        require(
            self.n.is_multiple_of(2)
                && (8..=512).contains(&self.n)
                && self.side > 0.
                && self.tolerance > 0.
                && self.gap > 0.
                && self.width > 0.
                && matches!(self.geometry.as_str(), "strips" | "parallel" | "smooth")
                && (self.geometry != "strips"
                    || (self.gap < self.side
                        && self.width < self.side
                        && aligned(self.gap)
                        && aligned(self.width))),
            "grid must resolve the plate coordinates",
        )
    }
}

// The same algorithm is compiled for each representation supported by the suite.
real_module! {
    mod simulation {
        use super::super::*;
        type Data = crate::common::Measurements<Real>;
        const PI: Real = crate::common::PI as Real;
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
    let slope = if r.values.contains_key("C_charge") {
        power(rows.iter().map(|r| (r["gap"], r["C_charge"])))
    } else {
        power(rows.iter().map(|r| (r["dx"], r["reference_error"])))
    };
    Ok((
        json!({"log_slope":slope,"preconditioner":"none","unmet_cg_targets":rows.iter().filter(|r|r["target_met"]==0.).count()}),
        [
            trace(r, "axis potential", "Height", "Potential"),
            trace(r, "residual", "CG iteration", "Residual norm"),
        ],
    ))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn uniform_capacitance() -> Result<()> {
        let p = Settings {
            n: 16,
            side: 1.,
            gap: 1.,
            width: 1.,
            tolerance: 1e-11,
            geometry: "parallel".into(),
        };
        let d = solve(&p, 0, &staged_math::compute::ExecutionContext::declare())?;
        assert_eq!(d["target_met"], 1.);
        use staged_math::compute::{ExecutionContext, Precision};
        let single = ExecutionContext::declare().with_precision(Precision::Single);
        let narrow = solve(&p, 0, &single)?;
        assert!(narrow["residual"] > narrow["threshold"]);
        assert_eq!(narrow["target_met"], 0.);
        assert!((narrow["C_charge"] - 1.).abs() < 1e-4);
        assert_eq!(analyze(&[narrow])?.0["unmet_cg_targets"], 1);
        assert!((d["C_charge"] - 1.).abs() < 1e-9 && d["reference_error"] < 1e-9);
        Ok(())
    }
}
