//! Resolve all real inputs once for the admitted study.
use super::*;

real_module! {
    mod resolved {
        use super::super::*;
        use staged_math::compute::{Inputs, Label, StorageDomain};
        type Signed = <Label as StorageDomain>::Value;
        type Points = crate::common::Points<Real>;
        type Data = crate::common::Measurements<Real>;
        include!("algorithm.rs");

        /// Compare the periodic bond sum with an explicit undirected edge list.
        /// Each edge appears once, including bonds that wrap around the lattice.
        pub(crate) fn staged_energy(
            fields: Fields,
            values: &Matrix<Signed>,
            adj: &Square,
            ctx: &dyn Executor,
        ) -> Result<Signed> {
            // Reduce an independently assembled bond list, in exact integer arithmetic.
            adj.validate(values)?;
            let edges: Samples<_> = adj
                .sites()
                .indices()
                .flat_map(|i| {
                    adj.neighbors(i)
                        .filter(move |&j| i < j)
                        .map(move |j| (i, j))
                })
                .collect();
            // Both labels are exact. Even at n = 512 the energy level is bounded by
            // 2*n*n, and this reference check only enumerates the 4 by 4 lattice.
            let spins = fields.field(Label, [values.cardinality()])?;
            let mut energy = fields.field(Label, [1])?;
            let mut inputs = Inputs::new();
            inputs.bind(&spins, values.components().to_vec())?;
            inputs.bind(&energy, [0])?;
            let reduction = fields.ordered(&mut energy, |mut e| {
                e.update_with("Ising bond energy", &spins, move |_, v, out| {
                    out[0] = edges.iter().map(|&(i, j)| -v[i] * v[j]).sum();
                    Ok(())
                })
            })?;
            let mut run = ctx.start(&fields.program().transition(reduction), &inputs)?;
            run.advance(1)?;
            Ok(run.state().observe(&energy)?[0])
        }
    }
}

/// Run one study point and export its completed diagnostics.
pub async fn solve(
    s: &Settings,
    seed: u64,
    ctx: &dyn Executor,
    progress: impl AsyncFnMut(),
) -> Result<Data> {
    s.validate()?;
    specialize!(ctx.manifest(), resolved, |fields, model| {
        let parameters = s.resolve(fields)?;
        model::solve(
            &parameters,
            seed,
            |spins, neighbors| model::staged_energy(fields, spins, neighbors, ctx),
            progress,
        )
        .await?
        .export()
    })
}
