//! Resolve inputs once, then run all numerical work at the admitted width.
use super::*;

precision_modules! {
    type DType = <Real as Binary>::D;
    type Points = crate::common::Points<Real>;
    type Complex = crate::common::Complex<Real>;
    const PI: Real = crate::common::PI as Real;
    const TAU: Real = crate::common::TAU as Real;
}

/// Run one study point and export completed diagnostics.
pub fn solve(s: &Settings, _seed: u64, ctx: &Execution) -> Result<Data> {
    s.validate()?;
    match ctx.precision {
        Precision::Single => single::solve(&s.resolve()?, ctx.require_gpu)?.export(),
        Precision::Double => double::solve(&s.resolve()?, ctx.require_gpu)?.export(),
    }
}
