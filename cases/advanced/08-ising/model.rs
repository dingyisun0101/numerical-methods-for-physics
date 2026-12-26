//! Sequential Metropolis sweeps with replacement on the periodic square lattice.
use crate::common::*;
inputs! {
    n: usize,
    temperature: Real,
    field: Real,
    warmup: usize,
    sweeps: usize,
    replica: usize,
    exact: bool,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (4..=512).contains(&self.n)
                && self.temperature > 0.
                && self.field.is_finite()
                && self.sweeps >= 64
                && (!self.exact || self.n == 4),
            "invalid Ising ensemble",
        )
    }
}

// The same algorithm is compiled for each representation supported by the suite.
real_module! {
    mod simulation {
        use super::super::*;
        use staged_math::compute::{Label, StorageDomain};
        type Signed = <Label as StorageDomain>::Value;
        type Points = crate::common::Points<Real>;
        type Data = crate::common::Measurements<Real>;
        include!("algorithm.rs");
    }
}

/// Prepare the study once, then export completed diagnostics for analysis.
pub async fn solve(
    s: &Settings,
    seed: u64,
    ctx: &dyn Executor,
    progress: impl AsyncFnMut(),
) -> Result<Data> {
    specialize!(ctx.manifest(), simulation, |fields, model| {
        let parameters = s.resolve()?;
        model::solve(fields, &parameters, seed, ctx, progress)
            .await?
            .export()
    })
}

fn distinct(rows: &[&Data], k: &str) -> Vec<Input> {
    let mut v: Vec<_> = rows.iter().map(|r| r[k]).collect();
    v.sort_by(Input::total_cmp);
    v.dedup();
    v
}
fn average(rows: &[&Data], l: Input, t: Input, key: &str) -> Option<Input> {
    let v: Vec<_> = rows
        .iter()
        .filter(|r| r["size"] == l && r["T"] == t)
        .filter_map(|r| r.values.get(key).copied())
        .collect();
    (!v.is_empty()).then(|| mean(&v))
}
fn scaling(rows: &[&Data]) -> Value {
    let sizes = distinct(rows, "size");
    let temperatures = distinct(rows, "T");
    let mut crossings = vec![];
    for &l in &sizes {
        if !sizes.contains(&(l * 2.)) {
            continue;
        }
        let gap = |t| Some(average(rows, l, t, "binder")? - average(rows, 2. * l, t, "binder")?);
        let mut roots = vec![];
        for w in temperatures.windows(2) {
            if let (Some(a), Some(b)) = (gap(w[0]), gap(w[1]))
                && a <= 0.
                && b > 0.
            {
                roots.push(w[0] - a * (w[1] - w[0]) / (b - a));
            }
        }
        if roots.len() == 1 {
            crossings.push((l, roots[0]));
        }
    }
    let Some(&(_, tc)) = crossings.last() else {
        return json!({"status":"no unique directed crossing"});
    };
    let at = |l, key| -> Option<Input> {
        let w = temperatures.windows(2).find(|w| w[0] <= tc && w[1] >= tc)?;
        let (a, b) = (average(rows, l, w[0], key)?, average(rows, l, w[1], key)?);
        Some(a + (b - a) * (tc - w[0]) / (w[1] - w[0]))
    };
    let max = |l, key| {
        temperatures
            .iter()
            .filter_map(|&t| average(rows, l, t, key))
            .max_by(Input::total_cmp)
    };
    let slope = |key| power(sizes.iter().filter_map(|&l| Some((l, at(l, key)?.abs()))));
    let inv = slope("binder_derivative");
    let nu = inv.filter(|v| *v > 0.).map(Input::recip);
    let beta_ratio = slope("abs_m").map(|v| -v);
    let gamma_ratio = power(sizes.iter().filter_map(|&l| Some((l, max(l, "chi_abs")?))));
    let heats: Points = sizes
        .iter()
        .filter_map(|&l| Some((l.ln(), max(l, "heat")?)))
        .collect();
    let weak: Points = heats.iter().map(|&(l, c)| ((0.1 * l).exp(), c)).collect();
    let eta = at(*sizes.last().unwrap(), "eta");
    let collapse: Vec<_> = rows
        .iter()
        .filter_map(|r| {
            let l = r["size"];
            Some([
                (r["T"] / tc - 1.) * l.powf(inv?),
                r["abs_m"] * l.powf(beta_ratio?),
                r["chi_abs"] / l.powf(gamma_ratio?),
            ])
        })
        .collect();
    json!({"Tc":tc,"crossings":crossings,"nu":nu,"beta_over_nu":beta_ratio,"gamma_over_nu":gamma_ratio,
        "beta":beta_ratio.zip(nu).map(|(x,y)|x*y),"gamma":gamma_ratio.zip(nu).map(|(x,y)|x*y),
        "alpha_effective":power(heats.iter().map(|&(l,v)|(l.exp(),v))),"heat_log_fit":fit(&heats),"heat_power_0.1_fit":fit(&weak),
        "alpha_status":"finite sizes cannot establish a divergence","eta":eta,"dynamic_z_m":slope("tau_m"),"dynamic_z_energy":slope("tau_E"),
        "hyperscaling_residual":beta_ratio.zip(gamma_ratio).map(|(b,g)|2.*b+g-2.),
        "collapse_x_m_chi_abs":collapse,"status":"exploratory finite sizes"})
}
pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let all: Vec<_> = rows.iter().collect();
    if r["field"] != 0. {
        let l = *distinct(&all, "size").last().unwrap();
        let mut estimates = vec![];
        for t in distinct(&all, "T") {
            let group: Vec<_> = all
                .iter()
                .copied()
                .filter(|r| r["size"] == l && r["T"] == t)
                .collect();
            let mut law = vec![];
            let mut symmetry = vec![];
            for h in distinct(&group, "field").into_iter().filter(|h| *h > 0.) {
                let get = |sign| {
                    mean(
                        &group
                            .iter()
                            .filter(|r| r["field"] == sign * h)
                            .map(|r| r["signed_m"])
                            .collect::<Vec<_>>(),
                    )
                };
                let (a, b) = (get(1.), get(-1.));
                if a.is_finite() && b.is_finite() {
                    law.push((h, ((a - b) / 2.).abs()));
                    symmetry.push((h, a + b));
                }
            }
            estimates.push(json!({"T":t,"size":l,"delta":power(law.into_iter()).filter(|v|*v>0.).map(Input::recip),"reversal_sum":symmetry}));
        }
        return Ok((
            json!({"bracketed_field_fits":estimates}),
            [
                trace(r, "magnetization", "Sweep", "m"),
                trace(r, "histogram", "m", "Frequency"),
            ],
        ));
    }
    let sizes = distinct(&all, "size");
    let mut estimates = if sizes.len() > 1 {
        scaling(&all)
    } else {
        json!({"sizes":sizes,"temperatures":distinct(&all,"T")})
    };
    let reps = distinct(&all, "replica");
    if sizes.len() >= 3 {
        estimates["omit_smallest"] = scaling(
            &all.iter()
                .copied()
                .filter(|r| r["size"] > sizes[0])
                .collect::<Vec<_>>(),
        );
        let leave: Vec<_> = reps
            .iter()
            .map(|rep| {
                scaling(
                    &all.iter()
                        .copied()
                        .filter(|r| r["replica"] != *rep)
                        .collect::<Vec<_>>(),
                )
            })
            .collect();
        for k in ["Tc", "nu", "beta", "gamma", "eta", "alpha_effective"] {
            let vals: Vec<_> = leave.iter().filter_map(|v| v[k].as_f64()).collect();
            if vals.len() == reps.len() && vals.len() >= 3 {
                let m = mean(&vals);
                let n = vals.len() as Input;
                estimates["jackknife_se"][k] = json!(
                    ((n - 1.) / n * vals.iter().map(|x| (x - m).powi(2)).sum::<Input>()).sqrt()
                );
            }
        }
        estimates["valid_jackknife_crossings"] =
            json!(leave.iter().filter(|v| v["Tc"].is_number()).count());
    }
    let charts = if sizes.len() > 1 {
        let curves = |key| {
            sizes
                .iter()
                .map(|&l| {
                    (
                        format!("L = {l}"),
                        distinct(&all, "T")
                            .into_iter()
                            .filter_map(|t| Some((t, average(&all, l, t, key)?)))
                            .collect(),
                    )
                })
                .collect()
        };
        [
            (
                "Binder crossings",
                "Temperature",
                "Binder cumulant",
                curves("binder"),
            ),
            (
                "Peak response",
                "Temperature",
                "Absolute susceptibility",
                curves("chi_abs"),
            ),
        ]
    } else if r.curves.is_empty() {
        [
            (
                "Enumeration",
                "Temperature",
                "Energy per site",
                vec![("Boltzmann".into(), series(rows, "T", "energy"))],
            ),
            (
                "Enumeration",
                "Temperature",
                "Absolute m",
                vec![("Boltzmann".into(), series(rows, "T", "abs_m"))],
            ),
        ]
    } else if rows.len() <= 6 {
        let lines = |name: &str| {
            rows.iter()
                .map(|row| (format!("T = {}", row["T"]), row.curves[name].clone()))
                .collect()
        };
        [
            ("Signed magnetization", "Sweep", "m", lines("magnetization")),
            (
                "Spin correlation",
                "Distance",
                "Correlation",
                lines("correlation"),
            ),
        ]
    } else {
        [
            trace(r, "magnetization", "Sweep", "m"),
            trace(r, "correlation", "Distance", "Correlation"),
        ]
    };
    Ok((estimates, charts))
}
