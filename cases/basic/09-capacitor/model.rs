//! Five-point Dirichlet systems. Unit permittivity and unit voltage difference.
use crate::common::*;
use staged_math::calculus::LinearOperator;
#[derive(Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "lowercase")]
pub enum Geometry {
    Strips,
    Parallel,
    Smooth,
}

staged_math::compute::parameters! {
    #[derive(Clone, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Settings {
        n: usize,
        side: Real,
        gap: Real,
        width: Real,
        tolerance: Real,
        geometry: Geometry,
    }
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
                && (self.geometry != Geometry::Strips
                    || (self.gap < self.side
                        && self.width < self.side
                        && aligned(self.gap)
                        && aligned(self.width))),
            "grid must resolve the plate coordinates",
        )
    }
}

#[path = "simulation.rs"]
mod simulation;
pub use simulation::solve;

#[path = "analysis.rs"]
mod analysis;
pub use analysis::analyze;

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
            geometry: Geometry::Parallel,
        };
        let d = solve(&p, 0, &staged_math::compute::ExecutionContext::declare())?;
        assert!(d.flags["target_met"]);
        use staged_math::compute::{ExecutionContext, Precision};
        let single = ExecutionContext::declare().with_precision(Precision::Single);
        let narrow = solve(&p, 0, &single)?;
        assert!(narrow["residual"] > narrow["threshold"]);
        assert!(!narrow.flags["target_met"]);
        assert!((narrow["C_charge"] - 1.).abs() < 1e-4);
        assert_eq!(analyze(&[narrow])?.0["unmet_cg_targets"], 1);
        assert!((d["C_charge"] - 1.).abs() < 1e-9 && d["reference_error"] < 1e-9);
        Ok(())
    }
}
