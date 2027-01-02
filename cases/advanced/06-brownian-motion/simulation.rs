//! Resolve inputs once, then run all numerical work at the admitted width.
use super::*;

precision_modules! {
    type DType = <Real as Binary>::D;
    type Points = crate::common::Points<Real>;
}

/// Run one study point and export completed diagnostics.
pub async fn solve(
    s: &Settings,
    seed: u64,
    ctx: &Execution,
    progress: impl AsyncFnMut(),
) -> Result<Data> {
    s.validate()?;
    match ctx.precision {
        Precision::Single => single::solve(&s.resolve()?, seed, ctx.require_gpu, progress)
            .await?
            .export(),
        Precision::Double => double::solve(&s.resolve()?, seed, ctx.require_gpu, progress)
            .await?
            .export(),
    }
}
