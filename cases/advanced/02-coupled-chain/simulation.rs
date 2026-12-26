//! Resolve all real inputs once for the admitted study.
use super::*;

real_module! {
    mod resolved {
        use super::super::*;
        type Complex = crate::common::Complex<Real>;
        type Data = crate::common::Measurements<Real>;
        const PI: Real = crate::common::PI as Real;
        const TAU: Real = crate::common::TAU as Real;
        include!("algorithm.rs");

        pub(crate) struct Experiment<'a> {
            pub(crate) fields: Fields,
            pub(crate) ctx: &'a dyn Executor,
        }

        struct Ring {
            batch: periodic::Batch<Real>,
            run: Box<dyn staged_math::compute::Evolution>,
        }
        impl Experiment<'_> {
            fn start(
                self,
                shape: [usize; 2],
                initial: periodic::Planes<Real>,
                step: periodic::Step<Real>,
            ) -> Result<Ring> {
                let batch = step.manifest(self.fields, shape, initial)?;
                let run = batch.start(self.ctx)?;
                Ok(Ring { batch, run })
            }
        }
        impl Ring {
            fn sample(&self) -> Result<periodic::Snapshot<Real>> {
                Ok(self.batch.sample(self.run.state())?)
            }
            fn advance(&mut self, steps: u64) -> Result<()> {
                self.run.advance(steps)
            }
        }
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
            model::Experiment { fields, ctx },
            FourierPlan::resolve(
                fields,
                parameters.steps / parameters.stride,
                Normalization::Inverse,
            )?,
            progress,
        )
        .await?
        .export()
    })
}
