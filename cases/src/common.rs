//! Shared numerical diagnostics for the dimensionless studies.
use num_traits::Float;
pub(crate) use serde::{Deserialize, Serialize};
pub(crate) use serde_json::{Value, json};
pub(crate) use staged_math::compute::{Executor, real_module, specialize};
use std::collections::BTreeMap;
pub(crate) use std::f64::consts::{PI, TAU};
use std::iter::Sum;
pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;
/// Decimal study inputs and exported chart coordinates use the interchange width.
pub type Input = f64;
pub(crate) use staged_math::{
    Axis,
    fourier::{Normalization, Transform, phase},
    quantities::{Natural, Positive},
    statistics::{self, Samples, Series},
    values::{Matrix, Vector},
};
pub(crate) type Points<R = Input> = Series<R>;
pub type Data = Measurements<Input>;
pub(crate) type Complex<R = Input> = staged_math::fourier::Complex<R>;

/// One solve or trajectory. Scalar columns are separate from ordered curves.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Measurements<R> {
    pub values: BTreeMap<String, R>,
    #[serde(default)]
    pub counts: BTreeMap<String, u64>,
    #[serde(default)]
    pub flags: BTreeMap<String, bool>,
    #[serde(default)]
    pub unresolved: BTreeMap<String, String>,
    pub curves: BTreeMap<String, Points<R>>,
}
impl<R> Measurements<R> {
    pub(crate) fn add(&mut self, name: &str, value: R) {
        self.values.insert(name.into(), value);
    }
    pub(crate) fn count(&mut self, name: &str, n: usize) {
        self.counts.insert(name.into(), Natural::count(n).value());
    }
    pub(crate) fn flag(&mut self, name: &str, value: bool) {
        self.flags.insert(name.into(), value);
    }
    pub(crate) fn missing(&mut self, name: &str, why: &str) {
        self.unresolved.insert(name.into(), why.into());
    }
    pub(crate) fn point(&mut self, name: &str, x: R, y: R) {
        self.curves.entry(name.into()).or_default().push((x, y));
    }
}
impl<R: Into<Input>> Measurements<R> {
    pub(crate) fn export(self) -> Result<Data> {
        let mut values: BTreeMap<_, Input> = self
            .values
            .into_iter()
            .map(|(k, v)| (k, v.into()))
            .collect();
        for (name, &count) in &self.counts {
            // Preserve integer identity even when a count doubles as a plot coordinate.
            values.insert(name.clone(), Natural::new(count).exact()?);
        }
        let data = Data {
            values,
            counts: self.counts,
            flags: self.flags,
            unresolved: self.unresolved,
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
        for (name, &n) in &self.counts {
            if self.values.get(name) != Some(&Natural::new(n).exact::<Input>()?) {
                return Err(format!("inconsistent count {name}").into());
            }
        }
        if self
            .flags
            .keys()
            .chain(self.unresolved.keys())
            .any(|name| self.values.contains_key(name))
        {
            return Err("a status cannot also be a measurement".into());
        }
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
    statistics::mean(a).expect("nonempty measurements")
}
pub(crate) fn fit<R: Float + Sum>(data: &[(R, R)]) -> Option<statistics::Fit<R>> {
    statistics::linear_fit(data).ok()
}
pub(crate) fn power<R: Float + Sum>(points: impl Iterator<Item = (R, R)>) -> Option<R> {
    statistics::power_fit(points).ok().map(|f| f.slope)
}
pub(crate) fn report_fit(fit: Option<statistics::Fit<Input>>) -> Value {
    fit.map(|f|json!({"slope":f.slope,"intercept":f.intercept,"rms":f.rms,"count":f.count,"range":f.range})).unwrap_or(Value::Null)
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
pub(crate) use statistics::crossing_period as period;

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
            let v: Samples<_> = group
                .iter()
                .filter_map(|r| r.values.get(key).copied())
                .collect();
            item[key] = json!({"mean":statistics::mean(&v),"se":statistics::standard_error(&v),"resolved":v.len()});
        }
        output.push(item);
    }
    json!(output)
}
