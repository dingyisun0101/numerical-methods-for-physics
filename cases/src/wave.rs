//! Conversion between typed complex states and exported wave amplitudes.
use num_complex::Complex as Amplitude;
use physics_numerics::Binary;
use wishbone::{prelude::*, storage::IntoStorage};

pub(crate) fn wave<R: Binary>(v: &[Amplitude<R>]) -> wishbone::Result<Vector<Complex, R::D>> {
    Vector::new(
        Axis::new(v.len(), None),
        Values(
            v.iter()
                .map(|z| Scalar::new([z.re.scalar(), z.im.scalar()]))
                .collect::<Vec<_>>(),
        ),
    )
}
pub(crate) fn amplitudes<R: Binary>(v: Vector<Complex, R::D>) -> Vec<Amplitude<R>> {
    v.into_tensor()
        .into_storage()
        .0
        .iter()
        .map(|z| {
            let [re, im] = z.components();
            Amplitude::new(R::read(re), R::read(im))
        })
        .collect()
}
