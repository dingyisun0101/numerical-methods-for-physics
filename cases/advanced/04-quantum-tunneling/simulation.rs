//! Resolve all real inputs once for the admitted study.
use super::*;

real_module! {
    mod resolved {
        use super::super::*;
        type Complex = crate::common::Complex<Real>;
        type Data = crate::common::Measurements<Real>;
        include!("algorithm.rs");
    }
}

/// Run one study point and export its completed diagnostics.
pub async fn solve(
    s: &Settings,
    _seed: u64,
    ctx: &dyn Executor,
    progress: impl AsyncFnMut(),
) -> Result<Data> {
    s.validate()?;
    specialize!(ctx.manifest(), resolved, |fields, model| {
        let parameters = s.resolve(fields)?;
        model::solve(
            &parameters,
            fields,
            ctx,
            Transform::resolve(
                fields,
                &Axis::named("position", parameters.n)?,
                Normalization::Inverse,
            )?,
            progress,
        )
        .await?
        .export()
    })
}
