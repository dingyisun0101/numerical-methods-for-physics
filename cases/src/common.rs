//! Shared numerical diagnostics for the dimensionless studies.
pub(crate) use serde::{Deserialize, Serialize};
pub(crate) use serde_json::{Value, json};
pub(crate) use staged_math::execution::ExecutionContext;
use std::collections::BTreeMap;
pub(crate) use std::f64::consts::{PI, TAU};
pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;
pub(crate) type Points = Vec<(f64, f64)>;

/// One solve or trajectory. Scalar columns are separate from ordered curves.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Data {
    pub values: BTreeMap<String, f64>,
    pub curves: BTreeMap<String, Points>,
}
impl Data {
    pub(crate) fn add(&mut self, name: &str, value: f64) {
        self.values.insert(name.into(), value);
    }
    pub(crate) fn point(&mut self, name: &str, x: f64, y: f64) {
        self.curves.entry(name.into()).or_default().push((x, y));
    }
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
impl std::ops::Index<&str> for Data {
    type Output = f64;
    fn index(&self, k: &str) -> &f64 {
        &self.values[k]
    }
}
pub(crate) fn mean(a: &[f64]) -> f64 {
    a.iter().sum::<f64>() / a.len() as f64
}
/// Centered regression with a free intercept. Degenerate designs stay unresolved.
pub(crate) fn fit(data: &[(f64, f64)]) -> Option<(f64, f64, f64)> {
    let n = data.len() as f64;
    let x = data.iter().map(|p| p.0).sum::<f64>() / n;
    let y = data.iter().map(|p| p.1).sum::<f64>() / n;
    let xx = data.iter().map(|p| (p.0 - x).powi(2)).sum::<f64>();
    let m = data.iter().map(|p| (p.0 - x) * (p.1 - y)).sum::<f64>() / xx;
    let b = y - m * x;
    let rms = (data
        .iter()
        .map(|p| (p.1 - b - m * p.0).powi(2))
        .sum::<f64>()
        / n)
        .sqrt();
    (m.is_finite() && b.is_finite() && rms.is_finite()).then_some((m, b, rms))
}
pub(crate) fn power(points: impl Iterator<Item = (f64, f64)>) -> Option<f64> {
    fit(&points
        .filter(|&(x, y)| x > 0. && y > 0.)
        .map(|(x, y)| (x.ln(), y.ln()))
        .collect::<Points>())
    .map(|p| p.0)
}
pub(crate) fn rng(seed: u64) -> Result<staged_math::algorithm::random::IndexedRng> {
    use staged_math::algorithm::random::*;
    Ok(IndexedRng::new(ResolvedRng::new(
        seed,
        RngMethod::IndexedSplitMix64,
    ))?)
}
pub(crate) fn require(ok: bool, message: &str) -> Result<()> {
    if !ok {
        return Err(message.to_owned().into());
    }
    Ok(())
}
/// Ascending eigenpairs of a real symmetric matrix. Each vector is a column.
pub(crate) fn spectrum(
    matrix: Vec<f64>,
    n: usize,
    ctx: &ExecutionContext,
) -> Result<Vec<(f64, Vec<f64>)>> {
    use staged_math::{
        MathematicalOperations, NewObject,
        domain::{Axis, Real},
        tensor::Matrix,
    };
    let mut a = Matrix::declare(
        Axis::with_length(n)?.with_name("row")?,
        Axis::with_length(n)?.with_name("column")?,
    )?
    .with_representation::<f64>()?;
    a.with_initializer(matrix)?;
    let eig = (&a)
        .hermitian_eigendecomposition()
        .write_result_to(NewObject)?
        .prepare(ctx)?
        .instantiate()?;
    let values = (&eig)
        .eigenvalues()
        .write_result_to(NewObject.codomain::<Real>())?
        .observe()?;
    let vectors = (&eig)
        .eigenvectors()
        .write_result_to(NewObject)?
        .observe()?;
    let v = vectors.native_values::<f64>()?;
    let mut pairs: Vec<_> = values
        .native_values::<f64>()?
        .iter()
        .enumerate()
        .map(|(j, &e)| (e, (0..n).map(|i| v[i * n + j]).collect()))
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(pairs)
}
/// Estimate periods from all downward crossings of an independently specified level.
pub(crate) fn period(series: &[(f64, f64)], level: f64) -> Result<f64> {
    let times: Vec<_> = series
        .windows(2)
        .filter(|w| w[0].1 > level && w[1].1 <= level)
        .map(|w| w[0].0 + (w[1].0 - w[0].0) * (w[0].1 - level) / (w[0].1 - w[1].1))
        .collect();
    require(times.len() > 1, "insufficient complete cycles")?;
    Ok((times[times.len() - 1] - times[0]) / (times.len() - 1) as f64)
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

pub(crate) use staged_math::scalar::ComplexValue as C64;
pub(crate) type Complex = C64<f64>;
pub(crate) fn phase(a: f64) -> Complex {
    Complex::new(a.cos(), a.sin())
}
/// Normalized inverse, unscaled forward. Axis zero is the sole spatial or temporal axis.
pub(crate) fn transform(
    v: Vec<Complex>,
    inverse: bool,
    ctx: &ExecutionContext,
) -> Result<Vec<Complex>> {
    use staged_math::{
        MathematicalOperations, ThisObject, algorithm::fourier::FourierNormalization::Inverse,
        domain::Axis, tensor::Tensor,
    };
    let axis = Axis::with_length(v.len())?;
    let mut def = Tensor::declare([axis.clone()])?.with_representation::<Complex>()?;
    def.with_initializer(v)?;
    let mut signal = def.prepare(ctx)?.instantiate()?;
    if inverse {
        (&mut signal)
            .inverse_discrete_fourier_transform(1, axis, Inverse)
            .write_result_to(ThisObject)?;
    } else {
        (&mut signal)
            .discrete_fourier_transform(1, axis, Inverse)
            .write_result_to(ThisObject)?;
    }
    Ok(signal.observe()?.native_values::<Complex>()?.to_vec())
}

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
