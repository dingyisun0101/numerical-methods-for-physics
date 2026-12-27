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

        use staged_math::stencil::{Boundary, Fields as Evolution};
        fn start_diffusion(
            fields: Fields,
            ctx: &dyn Executor,
            ratio: Real,
            temperature: Vector<Real>,
        ) -> Result<Evolution<Real, Vector<Real>, 1>> {
            Evolution::start(
                fields,
                ctx,
                Diffusion { ratio },
                Cell { temperature }.into_components(),
                Boundary::Periodic,
            )
        }
        #[cfg(test)]
        pub(crate) fn check_stencil(fields: Fields, ctx: &dyn Executor) -> Result<()> {
            let pulse = Axis::named("position", 4)?.vector(|i| Real::from(i == 0));
            let mut run = start_diffusion(fields, ctx, 0.25, pulse)?;
            run.advance(1)?;
            assert_eq!(
                run.sample(Cell::from_components)?.temperature.components(),
                &[0.5, 0.25, 0., 0.25]
            );

            // Compare two sides of the stability limit against an independent
            // pointwise evolution of the alternating eigenmode.
            for ratio in [0.375, 0.625] {
                let pulse =
                    Axis::named("position", 6)?.vector(|i| if i % 2 == 0 { -1. } else { 1. });
                let mut run = start_diffusion(fields, ctx, ratio, pulse.clone())?;
                let mut field = fields.real([pulse.len()])?;
                let mut inputs = staged_math::compute::Inputs::new();
                inputs.bind(&field, pulse.into_components())?;
                let multiplier = 1. - 4. * ratio;
                let scale = staged_math::stencil::pointwise(&mut field, move |x| multiplier * *x)?;
                let mut reference = ctx.start(&fields.program().transition(scale), &inputs)?;
                run.advance(5)?;
                reference.advance(5)?;
                assert_eq!(
                    run.sample(Cell::from_components)?.temperature.components(),
                    reference.state().observe(&field)?
                );
            }
            Ok(())
        }
    }
}

/// Run one study point and export its completed diagnostics.
pub fn solve(s: &Settings, _seed: u64, ctx: &dyn Executor) -> Result<Data> {
    s.validate()?;
    specialize!(ctx.manifest(), resolved, |fields, model| {
        let parameters = s.resolve(fields)?;
        model::solve(&parameters, fields, ctx)?.export()
    })
}

#[test]
fn periodic_impulse_and_alternating_modes() -> Result<()> {
    use staged_math::compute::{ExecutionContext, Precision};
    for precision in [Precision::Single, Precision::Double] {
        let ctx = ExecutionContext::declare().with_precision(precision);
        specialize!(ctx.manifest(), resolved, |fields, model| {
            model::check_stencil(fields, &ctx)?
        });
    }
    Ok(())
}
