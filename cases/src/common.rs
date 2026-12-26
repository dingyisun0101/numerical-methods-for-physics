//! Shared numerical diagnostics for the dimensionless studies.
use num_traits::Float;
pub(crate) use serde::{Deserialize, Serialize};
pub(crate) use serde_json::{Value, json};
pub(crate) use staged_math::compute::{Executor, Inputs, real_module, specialize};
use std::collections::BTreeMap;
pub(crate) use std::f64::consts::{PI, TAU};
use std::iter::Sum;
pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;
/// Decimal study inputs and exported chart coordinates use the interchange width.
pub type Input = f64;
pub(crate) type Points<R = Input> = Vec<(R, R)>;
pub type Data = Measurements<Input>;
pub(crate) type Complex<R = Input> = staged_math::fourier::Complex<R>;

/// One solve or trajectory. Scalar columns are separate from ordered curves.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Measurements<R> {
    pub values: BTreeMap<String, R>,
    pub curves: BTreeMap<String, Points<R>>,
}
impl<R> Measurements<R> {
    pub(crate) fn add(&mut self, name: &str, value: R) {
        self.values.insert(name.into(), value);
    }
    pub(crate) fn point(&mut self, name: &str, x: R, y: R) {
        self.curves.entry(name.into()).or_default().push((x, y));
    }
}
impl<R: Into<Input>> Measurements<R> {
    pub(crate) fn export(self) -> Result<Data> {
        let data = Data {
            values: self
                .values
                .into_iter()
                .map(|(k, v)| (k, v.into()))
                .collect(),
            curves: self
                .curves
                .into_iter()
                .map(|(k, v)| {
                    (
                        k,
                        v.into_iter().map(|(x, y)| (x.into(), y.into())).collect(),
                    )
                })
                .collect(),
        };
        data.validate()?;
        Ok(data)
    }
}
impl Data {
    pub fn validate(&self) -> Result<()> {
        if self.values.is_empty()
            || self.values.values().any(|v| !v.is_finite())
            || self
                .curves
                .values()
                .flatten()
                .any(|(x, y)| !x.is_finite() || !y.is_finite())
        {
            return Err("missing or nonfinite numerical measurement".into());
        }
        Ok(())
    }
}
impl<R> std::ops::Index<&str> for Measurements<R> {
    type Output = R;
    fn index(&self, k: &str) -> &R {
        &self.values[k]
    }
}
pub(crate) fn mean<R: Float + Sum>(a: &[R]) -> R {
    a.iter().copied().sum::<R>() / R::from(a.len()).unwrap()
}
/// Centered regression with a free intercept. Degenerate designs stay unresolved.
pub(crate) fn fit<R: Float + Sum>(data: &[(R, R)]) -> Option<(R, R, R)> {
    let n = R::from(data.len()).unwrap();
    let x = data.iter().map(|p| p.0).sum::<R>() / n;
    let y = data.iter().map(|p| p.1).sum::<R>() / n;
    let xx = data.iter().map(|p| (p.0 - x).powi(2)).sum::<R>();
    let m = data.iter().map(|p| (p.0 - x) * (p.1 - y)).sum::<R>() / xx;
    let b = y - m * x;
    let rms = (data.iter().map(|p| (p.1 - b - m * p.0).powi(2)).sum::<R>() / n).sqrt();
    (m.is_finite() && b.is_finite() && rms.is_finite()).then_some((m, b, rms))
}
pub(crate) fn power<R: Float + Sum>(points: impl Iterator<Item = (R, R)>) -> Option<R> {
    fit(&points
        .filter(|&(x, y)| x > R::zero() && y > R::zero())
        .map(|(x, y)| (x.ln(), y.ln()))
        .collect::<Points<R>>())
    .map(|p| p.0)
}
pub(crate) fn rng(seed: u64) -> staged_math::random::IndexedRng {
    staged_math::random::IndexedRng::splitmix64_v1(seed)
}

pub(crate) fn require(ok: bool, message: &str) -> Result<()> {
    if !ok {
        return Err(message.to_owned().into());
    }
    Ok(())
}
pub(crate) use staged_math::linear::symmetric_eigenpairs as spectrum;

/// Estimate periods from all downward crossings of an independently specified level.
pub(crate) fn period<R: Float>(series: &[(R, R)], level: R) -> Result<R> {
    let times: Vec<_> = series
        .windows(2)
        .filter(|w| w[0].1 > level && w[1].1 <= level)
        .map(|w| w[0].0 + (w[1].0 - w[0].0) * (w[0].1 - level) / (w[0].1 - w[1].1))
        .collect();
    require(times.len() > 1, "insufficient complete cycles")?;
    Ok((times[times.len() - 1] - times[0]) / R::from(times.len() - 1).unwrap())
}

type Label = &'static str;
pub type Chart = (Label, Label, Label, Vec<(String, Points)>);
pub type Analysis = Result<(Value, [Chart; 2])>;
pub(crate) fn trace(row: &Data, key: &'static str, x: &'static str, y: &'static str) -> Chart {
    (
        key,
        x,
        y,
        vec![("Measured".into(), row.curves[key].clone())],
    )
}
pub(crate) fn series(rows: &[Data], x: &str, y: &str) -> Points {
    let mut points: Points = rows.iter().map(|r| (r[x], r[y])).collect();
    points.sort_by(|a, b| a.0.total_cmp(&b.0));
    points
}

pub(crate) fn phase<R: Float>(a: R) -> Complex<R> {
    Complex::new(a.cos(), a.sin())
}
pub(crate) use staged_math::fourier::{FourierPlan, Normalization};
pub(crate) fn transform<R: staged_math::spectral::SpectralReal>(
    fields: staged_math::compute::Binding<R>,
    mut v: Vec<Complex<R>>,
    inverse: bool,
) -> Result<Vec<Complex<R>>> {
    let mut plan = FourierPlan::resolve(fields, v.len(), Normalization::Inverse)?;
    if inverse {
        plan.inverse(&mut v)?
    } else {
        plan.forward(&mut v)?
    }
    Ok(v)
}

pub(crate) fn resolve_real<R: Float>(source: Input) -> Result<R> {
    let value = R::from(source).ok_or("unrepresentable real input")?;
    require(
        value.is_finite() && (source == 0. || value != R::zero()),
        "real input outside selected precision",
    )?;
    Ok(value)
}

/// Preserve exact indices, method names and flags. Convert real parameters
/// together at the boundary after the executor has resolved the study.
macro_rules! inputs {
    ($($(#[$attr:meta])* $key:ident: $ty:ident),* $(,)?) => {
        #[derive(Clone, Serialize, Deserialize)]
        #[serde(deny_unknown_fields)]
        pub struct Settings<Real = Input> {
            $($(#[$attr])* $key: $ty,)*
        }
        impl Settings {
            fn resolve<R: num_traits::Float>(&self) -> Result<Settings<R>> {
                self.validate()?;
                Ok(Settings {
                    $($key: inputs!(@value self.$key, $ty),)*
                })
            }
        }
    };
    (@value $v:expr, Real) => { resolve_real($v)? };
    (@value $v:expr, $other:ident) => { $v.clone() };
}
pub(crate) use inputs;

/// Across independent seeds only. Keep a separate estimate for each design point.
pub(crate) fn replicates(rows: &[Data], keys: &[&str], observables: &[&str]) -> Value {
    let mut groups = BTreeMap::<Vec<u64>, Vec<&Data>>::new();
    for row in rows {
        groups
            .entry(keys.iter().map(|k| row[k].to_bits()).collect())
            .or_default()
            .push(row);
    }
    let mut output = vec![];
    for group in groups.values() {
        let n = group.len();
        let mut item = json!({"count":n});
        for &k in keys {
            item[k] = json!(group[0][k]);
        }
        for &key in observables {
            let v: Vec<_> = group.iter().map(|r| r[key]).collect();
            let m = mean(&v);
            let se = (n > 1).then(|| {
                (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n * (n - 1)) as f64).sqrt()
            });
            item[key] = json!({"mean":m,"se":se});
        }
        output.push(item);
    }
    json!(output)
}
