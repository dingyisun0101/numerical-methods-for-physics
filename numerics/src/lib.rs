//! Shared numerical conventions for the studies. The caller owns the runtime.
use num_traits::Float;
use std::iter::Sum;
use wishbone::{analysis, prelude::*, storage::IntoStorage};

pub mod statistics;
pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Precision {
    Single,
    #[default]
    Double,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Execution {
    pub precision: Precision,
    pub require_gpu: bool,
}

impl Execution {
    /// Select a width for an independent model run. Start Wishbone's default
    /// runtime if needed, leaving an existing configuration untouched.
    /// Workflow supplies its own execution context and task scope instead.
    pub fn standalone(precision: Precision) -> wishbone::Result<Self> {
        if Runtime::current().is_err()
            && let Err(error) = Runtime::DEFAULT.start()
            && error.reason != wishbone::Reason::AlreadyInitialized
        {
            return Err(error);
        }
        Ok(Self {
            precision,
            require_gpu: false,
        })
    }
}

pub trait Binary: Float + Sum + Into<f64> {
    type D: analysis::Precision;
    fn scalar(self) -> Scalar<Real, Self::D>;
    fn read(value: Scalar<Real, Self::D>) -> Self;
}
macro_rules! binary {
    ($width:ty,$dtype:ident) => {
        impl Binary for $width {
            type D = $dtype;
            fn scalar(self) -> Scalar<Real, Self::D> {
                scalar!(Real, $dtype, self)
            }
            fn read(value: Scalar<Real, Self::D>) -> Self {
                value.native()
            }
        }
    };
}
binary!(f32, F32);
binary!(f64, F64);

pub fn convert<R: Binary>(name: &str, x: f64) -> Result<R> {
    let value = R::from(x).filter(|v| v.is_finite() && (x == 0.0 || !v.is_zero()));
    value.ok_or_else(|| format!("{name} is unrepresentable at the requested precision").into())
}

pub fn vector<R: Binary>(values: &[R]) -> wishbone::Result<Vector<Real, R::D>> {
    Vector::new(
        Axis::new(values.len(), None),
        Values(values.iter().copied().map(R::scalar).collect::<Vec<_>>()),
    )
}

pub fn samples<R: Binary>(v: Vector<Real, R::D>) -> Vec<R> {
    v.into_tensor()
        .into_storage()
        .0
        .iter()
        .map(R::read)
        .collect()
}

pub fn square<R: Binary>(
    n: usize,
    f: impl Fn(usize, usize) -> R,
) -> wishbone::Result<Matrix<Real, R::D>> {
    let axis = Axis::new(n, None);
    let values = (0..n * n)
        .map(|k| f(k / n, k % n).scalar())
        .collect::<Vec<_>>();
    Matrix::new(axis.clone(), axis, Values(values), Property::GENERAL)
}
