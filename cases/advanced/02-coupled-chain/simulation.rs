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

        use staged_math::stencil::{Boundary, Fields as Evolution};

        enum Excitation {
            Pulse(usize),
            Cosine,
            Sine,
        }
        fn start(
            fields: Fields,
            ctx: &dyn Executor,
            sites: &Axis,
            translated: bool,
            dynamics: Dynamics,
        ) -> Result<Evolution<Real, Matrix<Real>, 2>> {
            let n = sites.length();
            let sources = Axis::named("excitation", if translated { n + 2 } else { 3 })?;
            let packet = sites.vector(wave_packet(n));
            let source = sources.vector(|i| match i {
                0 => Excitation::Pulse(0),
                1 => Excitation::Cosine,
                2 => Excitation::Sine,
                j => Excitation::Pulse(j - 2),
            });
            let initial = Phase {
                position: sites.matrix(&sources, |i, j| match source[j] {
                    Excitation::Pulse(origin) => pulse(i, origin, n),
                    Excitation::Cosine => packet[i].0.re,
                    Excitation::Sine => packet[i].0.im,
                })?,
                velocity: sites.matrix(&sources, |i, j| match source[j] {
                    Excitation::Pulse(_) => 0.,
                    Excitation::Cosine => packet[i].1.re,
                    Excitation::Sine => packet[i].1.im,
                })?,
            };
            Evolution::start(
                fields,
                ctx,
                dynamics,
                initial.into_components(),
                Boundary::Periodic,
            )
        }
        struct Displacements(Matrix<Real>);
        impl Displacements {
            fn pulse(&self, i: usize, origin: usize) -> Real {
                self.0[(i, if origin == 0 { 0 } else { origin + 2 })]
            }
            fn packet_power(&self, i: usize) -> Real {
                self.0[(i, 1)].powi(2) + self.0[(i, 2)].powi(2)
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
        let times = Axis::named("sample time", parameters.steps / parameters.stride)?;
        model::solve(
            &parameters,
            fields,
            ctx,
            Transform::resolve(fields, &times, Normalization::Inverse)?,
            progress,
        )
        .await?
        .export()
    })
}
