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

        use staged_math::stencil::{Boundary, Running};

        pub(crate) struct Experiment<'a> {
            pub(crate) fields: Fields,
            pub(crate) ctx: &'a dyn Executor,
        }

        impl Experiment<'_> {
            fn start(
                &self,
                diffusion: Diffusion,
                temperature: Vec<Real>,
            ) -> Result<Running<Real, { Diffusion::COMPONENTS }>> {
                let shape = [temperature.len(), 1];
                let batch = diffusion.initialize(Cell { temperature })
                    .manifest(self.fields, shape, Boundary::Periodic)?;
                batch.start(self.ctx)
            }

            fn fourier(&self, n: usize) -> Result<FourierPlan<Real>> {
                Ok(FourierPlan::resolve(self.fields, n, Normalization::Inverse)?)
            }

            #[cfg(test)]
            pub(crate) fn check_stencil(&self) -> Result<()> {
                let mut run = self.start(Diffusion { ratio: 0.25 }, vec![1., 0., 0., 0.])?;
                run.advance(1)?;
                let sample = run.sample()?;
                assert_eq!(Cell::view(&sample).temperature, &[0.5, 0.25, 0., 0.25]);

                // Compare two sides of the stability limit against an independent
                // pointwise evolution of the alternating eigenmode.
                for ratio in [0.375, 0.625] {
                    let pulse = vec![-1., 1., -1., 1., -1., 1.];
                    let mut run = self.start(Diffusion { ratio }, pulse.clone())?;
                    let mut field = self.fields.real([pulse.len()])?;
                    let mut inputs = Inputs::new();
                    inputs.bind(&field, pulse)?;
                    let multiplier = 1. - 4. * ratio;
                    let scale = staged_math::stencil::pointwise(&mut field, move |x| multiplier * *x)?;
                    let mut reference = self.ctx.start(&self.fields.program().transition(scale), &inputs)?;
                    run.advance(5)?;
                    reference.advance(5)?;
                    let sample = run.sample()?;
                    assert_eq!(Cell::view(&sample).temperature, reference.state().observe(&field)?);
                }
                Ok(())
            }
        }
    }
}

/// Run one study point and export its completed diagnostics.
pub fn solve(s: &Settings, _seed: u64, ctx: &dyn Executor) -> Result<Data> {
    s.validate()?;
    specialize!(ctx.manifest(), resolved, |fields, model| {
        let parameters = s.resolve(fields)?;
        model::solve(&parameters, model::Experiment { fields, ctx })?.export()
    })
}

#[test]
fn periodic_impulse_and_alternating_modes() -> Result<()> {
    use staged_math::compute::{ExecutionContext, Precision};
    for precision in [Precision::Single, Precision::Double] {
        let ctx = ExecutionContext::declare().with_precision(precision);
        specialize!(ctx.manifest(), resolved, |fields, model| {
            model::Experiment { fields, ctx: &ctx }.check_stencil()?
        });
    }
    Ok(())
}
