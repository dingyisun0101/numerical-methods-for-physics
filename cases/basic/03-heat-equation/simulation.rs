//! Resolve all real inputs once for the admitted study.
use super::*;

real_module! {
    mod resolved {
        use super::super::*;
        type Points = crate::common::Points<Real>;
        type Complex = crate::common::Complex<Real>;
        type Data = crate::common::Measurements<Real>;
        const PI: Real = crate::common::PI as Real;
        const TAU: Real = crate::common::TAU as Real;
        include!("algorithm.rs");

        /// The alternating mode is an eigenvector of the periodic forward stencil.
        /// Propagate its known multiplier on a scalar field independently of the stencil.
        pub(crate) fn alternating_field(
            fields: Fields,
            s: &Settings<Real>,
            ctx: &dyn Executor,
        ) -> Result<Vec<Real>> {
            let mut field = fields.real([s.n])?;
            let mut inputs = Inputs::new();
            inputs.bind(
                &field,
                (0..s.n)
                    .map(|i| {
                        if (i + s.mode).is_multiple_of(2) {
                            1.0
                        } else {
                            -1.0
                        }
                    })
                    .collect::<Vec<_>>(),
            )?;
            let multiplier = 1. - 4. * s.ratio;
            let scale = staged_math::stencil::pointwise(&mut field, move |x| multiplier * *x)?;
            let mut run = ctx.start(&fields.program().transition(scale), &inputs)?;
            run.advance(s.steps as u64)?;
            Ok(run.state().observe(&field)?)
        }
    }
}

/// Run one study point and export its completed diagnostics.
pub fn solve(s: &Settings, _seed: u64, ctx: &dyn Executor) -> Result<Data> {
    s.validate()?;
    specialize!(ctx.manifest(), resolved, |fields, model| {
        let parameters = s.resolve(fields)?;
        model::solve(
            &parameters,
            FourierPlan::resolve(fields, parameters.n, Normalization::Inverse)?,
            || model::alternating_field(fields, &parameters, ctx),
        )?
        .export()
    })
}
