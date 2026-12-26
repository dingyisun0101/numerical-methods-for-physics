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

        use staged_math::stencil::{Boundary, Running, Snapshot};

        pub(crate) struct Experiment<'a> {
            pub(crate) fields: Fields,
            pub(crate) ctx: &'a dyn Executor,
            pub(crate) shape: [usize; 2],
        }

        impl Experiment<'_> {
            fn start(&self, dynamics: Dynamics) -> Result<Running<Real, { Dynamics::COMPONENTS }>> {
                let [sites, columns] = self.shape;
                let packet = wave_packet(sites);
                let mut position = Vec::with_capacity(sites * columns);
                let mut velocity = Vec::with_capacity(sites * columns);
                for site in 0..sites {
                    // The reference pulse and two packet quadratures come first.
                    let (z, w) = packet(site);
                    position.extend([pulse(site, 0, sites), z.re, z.im]);
                    velocity.extend([0., w.re, w.im]);
                    for origin in 1..columns - 2 {
                        position.push(pulse(site, origin, sites));
                        velocity.push(0.);
                    }
                }
                let initial = Phase { position, velocity };
                let batch = dynamics.initialize(initial)
                    .manifest(self.fields, self.shape, Boundary::Periodic)?;
                batch.start(self.ctx)
            }

            fn displacements<'a>(
                &self,
                sample: &'a Snapshot<Real, { Dynamics::COMPONENTS }>,
            ) -> Displacements<'a> {
                Displacements { values: Phase::view(sample).position, columns: self.shape[1] }
            }
        }

        struct Displacements<'a> {
            values: &'a [Real],
            columns: usize,
        }

        impl Displacements<'_> {
            fn pulse(&self, site: usize, origin: usize) -> Real {
                let column = if origin == 0 { 0 } else { 2 + origin };
                self.values[site * self.columns + column]
            }

            fn packet_power(&self, site: usize) -> Real {
                let start = site * self.columns;
                self.values[start + 1].powi(2) + self.values[start + 2].powi(2)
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
        let columns = if parameters.translated_pulses {
            parameters.n + 2
        } else {
            3
        };
        model::solve(
            &parameters,
            model::Experiment {
                fields,
                ctx,
                shape: [parameters.n, columns],
            },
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
