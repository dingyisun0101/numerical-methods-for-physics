//! Sequential Metropolis sweeps with replacement on the periodic square lattice.
use crate::common::*;
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    n: usize,
    temperature: f64,
    field: f64,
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
fn neighbors(n: usize) -> Vec<[usize; 4]> {
    (0..n * n)
        .map(|i| {
            let x = i % n;
            let y = i / n;
            [
                y * n + (x + 1) % n,
                y * n + (x + n - 1) % n,
                (i + n) % (n * n),
                ((y + n - 1) % n) * n + x,
            ]
        })
        .collect()
}
fn sums(spins: &[i32], adj: &[[usize; 4]]) -> (i32, i32) {
    let bonds = adj
        .iter()
        .enumerate()
        .map(|(i, p)| spins[i] * (spins[p[0]] + spins[p[2]]))
        .sum();
    (bonds, spins.iter().sum())
}
fn local(spins: &[i32], adj: &[[usize; 4]], i: usize) -> i32 {
    2 * spins[i] * adj[i].iter().map(|&j| spins[j]).sum::<i32>()
}
fn tau(v: &[f64]) -> f64 {
    let avg = mean(v);
    let var = v.iter().map(|x| (x - avg).powi(2)).sum::<f64>();
    let mut t = 0.5;
    if var == 0. {
        return v.len() as f64;
    }
    for lag in 1..v.len() / 4 {
        let c = v
            .iter()
            .zip(&v[lag..])
            .map(|(x, y)| (x - avg) * (y - avg))
            .sum::<f64>()
            / var;
        if c <= 0. || lag as f64 > 6. * t {
            break;
        }
        t += c;
    }
    t
}
/// Weighted sufficient statistics for exact enumeration or unit-weight Monte Carlo.
#[derive(Default)]
struct Moments {
    sum: [f64; 9],
}
impl Moments {
    fn add(&mut self, m: f64, e: f64, w: f64) {
        let z = m * m;
        for (a, x) in
            self.sum
                .iter_mut()
                .zip([1., m, m.abs(), z, z * z, e, e * e, z * e, z * z * e])
        {
            *a += w * x;
        }
    }
    fn finish(&self, t: f64, n: f64, d: &mut Data) {
        let [_, m, a, b, c, e, ee, be, ce] = self.sum.map(|x| x / self.sum[0]);
        let db = (be - b * e) / (t * t);
        let dc = (ce - c * e) / (t * t);
        for (name, value) in [
            ("signed_m", m),
            ("abs_m", a),
            ("energy", e / n),
            ("binder", 1. - c / (3. * b * b)),
            ("binder_derivative", (2. * c * db / b - dc) / (3. * b * b)),
            ("heat", (ee - e * e) / (n * t * t)),
            ("chi", n * (b - m * m) / t),
            ("chi_abs", n * (b - a * a) / t),
        ] {
            d.add(name, value);
        }
    }
}
// Count unlike pairs on each periodic axis. One bit encodes the sign of a spin.
// Above a machine word in width use the direct estimator for arbitrary grids.
fn axis_sums(spins: &[i32], n: usize, sums: &mut [i32]) {
    if n <= 64 {
        let mut rows = [0u64; 64];
        for (bits, row) in rows.iter_mut().zip(spins.chunks_exact(n)) {
            *bits = row.iter().fold(0, |b, &s| (b << 1) | u64::from(s > 0));
        }
        let mask = u64::MAX >> (64 - n);
        sums[0] = (2 * n * n) as i32;
        for (r, total) in sums.iter_mut().enumerate().skip(1) {
            let mut unlike = 0;
            for y in 0..n {
                let row = rows[y];
                let shifted = ((row >> r) | (row << (n - r))) & mask;
                unlike += (row ^ shifted).count_ones() + (row ^ rows[(y + r) % n]).count_ones();
            }
            *total = (2 * n * n) as i32 - 2 * unlike as i32;
        }
    } else {
        for (r, total) in sums.iter_mut().enumerate() {
            *total = spins
                .iter()
                .enumerate()
                .map(|(i, &s)| {
                    s * (spins[i / n * n + (i % n + r) % n] + spins[(i + r * n) % spins.len()])
                })
                .sum();
        }
    }
}

#[test]
fn packed_correlations_match_direct_pairs() {
    for n in [4, 7, 24, 48, 63, 64, 65] {
        let spins: Vec<_> = (0..n * n)
            .map(|i| if (i * i + 17 * i) % 37 < 15 { 1 } else { -1 })
            .collect();
        let mut sums = vec![0; n / 2 + 1];
        axis_sums(&spins, n, &mut sums);
        for (r, &actual) in sums.iter().enumerate() {
            let mut expected = 0;
            for y in 0..n {
                for x in 0..n {
                    expected += spins[y * n + x]
                        * (spins[y * n + (x + r) % n] + spins[(y + r) % n * n + x]);
                }
            }
            assert_eq!(actual, expected);
        }
    }
}

/// Compare the periodic bond sum with an explicit undirected edge list.
/// Each edge appears once, including bonds that wrap around the lattice.
fn staged_energy(values: &[i32], adj: &[[usize; 4]], ctx: &dyn Executor) -> Result<i64> {
    // Reduce an independently assembled bond list, in exact integer arithmetic.
    let edges: Vec<_> = adj
        .iter()
        .enumerate()
        .flat_map(|(i, ns)| {
            ns.iter()
                .copied()
                .filter(move |&j| i < j)
                .map(move |j| (i, j))
        })
        .collect();
    let spins = Field::<i32>::new([values.len()])?;
    let mut energy = Field::<i64>::new([1])?;
    let mut inputs = Inputs::new();
    inputs.bind(&spins, values.to_vec())?;
    inputs.bind(&energy, [0])?;
    let reduction = Transition::ordered(&mut energy, |mut e| {
        e.update_with("Ising bond energy", &spins, move |_, v, out| {
            out[0] = edges
                .iter()
                .map(|&(i, j)| -i64::from(v[i]) * i64::from(v[j]))
                .sum();
            Ok(())
        })
    })?;
    let mut run = ctx.start(&Program::declare().transition(reduction), &inputs)?;
    run.advance(1)?;
    Ok(run.state().observe(&energy)?[0])
}
/// Compute one result, yielding between complete numerical blocks.
pub async fn solve(
    s: &Settings,
    seed: u64,
    ctx: &dyn Executor,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let (n, t, h) = (s.n, s.temperature, s.field);
    let count = n * n;
    let nf = count as f64;
    let adj = neighbors(n);
    let random = rng(seed);
    let mut spins: Vec<i32> = (0..count)
        .map(|i| {
            if s.replica % 2 == 1 && random.at(0, 1).event(i as u64, 0).unit_f64(0) < 0.5 {
                -1
            } else {
                1
            }
        })
        .collect();
    let mut d = Data::default();
    let mut moments = Moments::default();
    for (key, val) in [
        ("size", n as f64),
        ("T", t),
        ("field", h),
        ("replica", s.replica as f64),
    ] {
        d.add(key, val);
    }
    if s.exact {
        let mut levels = std::collections::BTreeSet::new();
        for mask in 0..65536 {
            if mask > 0 && mask % 4096 == 0 {
                progress().await;
            }
            for (i, z) in spins.iter_mut().enumerate() {
                *z = 2 * ((mask >> i) & 1) - 1;
            }
            let (b, m) = sums(&spins, &adj);
            // Check a representative of every zero-field level during enumeration.
            if h == 0. && levels.insert(-b) {
                require(
                    staged_energy(&spins, &adj, ctx)? == i64::from(-b),
                    "staged Ising energy mismatch",
                )?;
            }
            let e = -(b as f64) - h * m as f64;
            for i in 0..count {
                let de = local(&spins, &adj, i);
                spins[i] *= -1;
                let (after, next) = sums(&spins, &adj);
                spins[i] *= -1;
                require(
                    b - after == de && next == m - 2 * spins[i],
                    "local energy disagreement",
                )?;
            }
            moments.add(m as f64 / nf, e, ((-(2. + h.abs()) * nf - e) / t).exp());
        }
        if h == 0. {
            d.add("checked_energy_levels", levels.len() as f64);
        }
        moments.finish(t, nf, &mut d);
        return Ok(d);
    }
    let mut accepted = 0;
    let mut corr = vec![0.; n / 2 + 1];
    let mut pairs = vec![0; corr.len()];
    let mut hist = vec![0.; count + 1];
    let mut mag = vec![];
    let mut energy = vec![];
    let probabilities: [[f64; 5]; 2] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let de = 4. * (j as f64 - 2.) + 2. * (2. * i as f64 - 1.) * h;
            (-de / t).exp().min(1.)
        })
    });
    let (mut bonds, mut m) = sums(&spins, &adj);
    for sweep in 0..s.warmup + s.sweeps {
        if sweep > 0 && sweep.is_multiple_of(256) {
            progress().await;
        }
        let proposals = random.at(sweep as u64, 2);
        let acceptance = random.at(sweep as u64, 3);
        for attempt in 0..count {
            let i = proposals
                .event(attempt as u64, 0)
                .uniform_index(count as u64)?
                .ok_or("empty lattice")? as usize;
            let db = local(&spins, &adj, i);
            let p = probabilities[usize::from(spins[i] > 0)][((db + 8) / 4) as usize];
            if acceptance.event(attempt as u64, 0).unit_f64(0) < p {
                m -= 2 * spins[i];
                bonds -= db;
                spins[i] *= -1;
                if sweep >= s.warmup {
                    accepted += 1;
                }
            }
        }
        if sweep < s.warmup {
            continue;
        }
        let u = m as f64 / nf;
        let e = -(bonds as f64) - h * m as f64;
        moments.add(u, e, 1.);
        mag.push(u.abs());
        energy.push(e);
        hist[((m + count as i32) / 2) as usize] += 1.;
        d.point("spin sums", bonds as f64, m as f64);
        d.point("magnetization", sweep as f64, u);
        if h == 0. {
            axis_sums(&spins, n, &mut pairs);
            for (v, &sum) in corr.iter_mut().zip(&pairs) {
                *v += sum as f64 / (2. * nf * s.sweeps as f64);
            }
        }
    }
    require(
        sums(&spins, &adj) == (bonds, m),
        "incremental Ising totals diverged",
    )?;
    moments.finish(t, nf, &mut d);
    d.add("acceptance", accepted as f64 / (nf * s.sweeps as f64));
    d.add("tau_m", tau(&mag));
    d.add("tau_E", tau(&energy));
    d.add("effective_m", mag.len() as f64 / (2. * tau(&mag)));
    d.add(
        "half_shift",
        mean(&mag[mag.len() / 2..]) - mean(&mag[..mag.len() / 2]),
    );
    for (i, p) in hist.iter().enumerate() {
        d.point("histogram", 2. * i as f64 / nf - 1., p / s.sweeps as f64);
    }
    if h == 0. {
        for (r, &c) in corr.iter().enumerate() {
            d.point("correlation", r as f64, c);
        }
        let g = d.curves["correlation"].clone();
        if let Some(slope) = power(
            g.iter()
                .copied()
                .filter(|&(r, _)| r >= 2. && r <= n as f64 / 3.),
        ) {
            d.add("eta", -slope);
        }
        if let Some((slope, _, _)) = fit(&g
            .iter()
            .filter(|&&(r, v)| r >= 1. && r <= n as f64 / 3. && v > 0.)
            .map(|&(r, v)| (r, v.ln()))
            .collect::<Points>())
            && slope < 0.
        {
            d.add("xi", -1. / slope);
        }
    }
    Ok(d)
}

fn distinct(rows: &[&Data], k: &str) -> Vec<f64> {
    let mut v: Vec<_> = rows.iter().map(|r| r[k]).collect();
    v.sort_by(f64::total_cmp);
    v.dedup();
    v
}
fn average(rows: &[&Data], l: f64, t: f64, key: &str) -> Option<f64> {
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
    let at = |l, key| -> Option<f64> {
        let w = temperatures.windows(2).find(|w| w[0] <= tc && w[1] >= tc)?;
        let (a, b) = (average(rows, l, w[0], key)?, average(rows, l, w[1], key)?);
        Some(a + (b - a) * (tc - w[0]) / (w[1] - w[0]))
    };
    let max = |l, key| {
        temperatures
            .iter()
            .filter_map(|&t| average(rows, l, t, key))
            .max_by(f64::total_cmp)
    };
    let slope = |key| power(sizes.iter().filter_map(|&l| Some((l, at(l, key)?.abs()))));
    let inv = slope("binder_derivative");
    let nu = inv.filter(|v| *v > 0.).map(f64::recip);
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
            estimates.push(json!({"T":t,"size":l,"delta":power(law.into_iter()).filter(|v|*v>0.).map(f64::recip),"reversal_sum":symmetry}));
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
                let n = vals.len() as f64;
                estimates["jackknife_se"][k] = json!(
                    ((n - 1.) / n * vals.iter().map(|x| (x - m).powi(2)).sum::<f64>()).sqrt()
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
