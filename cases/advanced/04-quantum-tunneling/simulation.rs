//! Resolve all real inputs once for the admitted study.
use super::*;

real_module! {
    mod resolved {
        use super::super::*;
        type Complex = crate::common::Complex<Real>;
        type Data = crate::common::Measurements<Real>;
        const TAU: Real = crate::common::TAU as Real;
        include!("algorithm.rs");

        pub(crate) struct Experiment<'a> {
            pub(crate) fields: Fields,
            pub(crate) ctx: &'a dyn Executor,
        }

        impl Experiment<'_> {
            fn start(
                self,
                initial: Vec<Complex>,
                potential_half: Vec<Complex>,
                kinetic_step: Vec<Complex>,
            ) -> Result<impl FnMut(u64) -> Result<Vec<Complex>>> {
                let n = initial.len();
                let mut psi = spectral::signal(self.fields, [n])?;
                let half = spectral::signal(self.fields, [n])?;
                let kinetic = spectral::signal(self.fields, [n])?;
                let mut inputs = Inputs::new();
                inputs.bind(&psi, initial)?;
                inputs.bind(&half, potential_half)?;
                inputs.bind(&kinetic, kinetic_step)?;
                let program = spectral::program(
                    &mut psi,
                    &[Multiply(&half), Forward, Multiply(&kinetic), Inverse, Multiply(&half)],
                )?;
                let mut state = self.ctx.start(&program, &inputs)?;
                Ok(move |steps| {
                    if steps > 0 {
                        state.advance(steps)?;
                    }
                    Ok(state.state().observe(&psi)?)
                })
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
            FourierPlan::resolve(fields, parameters.n, Normalization::Inverse)?,
            progress,
        )
        .await?
        .export()
    })
}
