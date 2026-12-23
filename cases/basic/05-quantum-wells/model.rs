//! Dirichlet Hamiltonian with an independent complex implicit midpoint solve.
use crate::common::*;
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    n: usize,
    length: f64,
    height: f64,
    width: f64,
    step: f64,
    steps: usize,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (12..=512).contains(&self.n)
                && self.length > self.width
                && self.width >= 0.
                && self.height >= 0.
                && self.step > 0.
                && self.steps > 0,
            "invalid well",
        )
    }
}
pub fn solve(s: &Settings, _: u64, ctx: &ExecutionContext) -> Result<Data> {
    let n = s.n;
    let a = s.length / (n + 1) as f64;
    let x: Vec<_> = (1..=n).map(|i| a * i as f64 - s.length / 2.).collect();
    let off = -0.5 / a.powi(2);
    let diag: Vec<_> = x
        .iter()
        .map(|q| -2. * off + if q.abs() < s.width / 2. { s.height } else { 0. })
        .collect();
    let mut matrix = vec![0.; n * n];
    for i in 0..n {
        matrix[i * n + i] = diag[i];
        if i > 0 {
            matrix[i * n + i - 1] = off;
            matrix[(i - 1) * n + i] = off;
        }
    }
    let eigen = spectrum(matrix, n, ctx)?;
    let mut d = Data::default();
    let mut worst = 0f64;
    for (j, (e, v)) in eigen.iter().enumerate() {
        let mode = (j + 1) as f64;
        d.point("energy ladder", mode, *e);
        if s.height == 0. {
            let reference = 2. * (mode * PI / (2. * (n + 1) as f64)).sin().powi(2) / a.powi(2);
            require(
                (e - reference).abs() < 1e-8 * reference.max(1.),
                "box spectrum mismatch",
            )?;
        }
        if j < 4 {
            let parity: f64 = v.iter().zip(v.iter().rev()).map(|(u, w)| u * w).sum();
            d.add(&format!("parity_{j}"), parity);
            for i in 0..n {
                let neighbors =
                    if i == 0 { 0. } else { v[i - 1] } + v.get(i + 1).copied().unwrap_or(0.);
                worst = worst.max(((diag[i] - e) * v[i] + off * neighbors).abs());
                d.point(&format!("eigenfunction {j}"), x[i], v[i] / a.sqrt());
            }
        }
    }
    let gap = eigen[1].0 - eigen[0].0;
    require(
        gap > 100. * worst && d["parity_0"] > 0.99 && d["parity_1"] < -0.99,
        "unresolved even/odd pair",
    )?;
    d.add("length", s.length);
    d.add("a", a);
    d.add("height", s.height);
    d.add("width", s.width);
    d.add("gap", gap);
    d.add("energy_1", eigen[0].0);
    if s.height == 0. {
        d.add(
            "grid_error",
            (eigen[0].0 - PI.powi(2) / (2. * s.length.powi(2))).abs(),
        );
    }
    d.add("residual", worst);
    d.add("predicted_period", TAU / gap);
    let sign = (0..n / 2)
        .map(|i| eigen[0].1[i] * eigen[1].1[i])
        .sum::<f64>()
        .signum();
    // sqrt(a)-weighted amplitudes have unit Euclidean norm.
    let mut psi: Vec<_> = (0..n)
        .map(|i| Complex::new((eigen[0].1[i] + sign * eigen[1].1[i]) / 2f64.sqrt(), 0.))
        .collect();
    let z = Complex::new(0., s.step / 2.);
    let c = z * off;
    let mut inv = vec![Complex::default(); n];
    for i in 0..n {
        inv[i] = (1. + z * diag[i]
            - if i == 0 {
                Complex::default()
            } else {
                c * c * inv[i - 1]
            })
        .inv();
    }
    let mut rhs = psi.clone();
    let mut err = 0f64;
    for t in 0..=s.steps {
        if t > 0 {
            for i in 0..n {
                let left = if i == 0 {
                    Complex::default()
                } else {
                    psi[i - 1] + rhs[i - 1]
                };
                rhs[i] = ((1. - z * diag[i]) * psi[i]
                    - c * (left + psi.get(i + 1).copied().unwrap_or_default()))
                    * inv[i];
            }
            for i in (0..n).rev() {
                psi[i] = rhs[i] - inv[i] * c * psi.get(i + 1).copied().unwrap_or_default();
            }
        }
        if t % 4 == 0 {
            let left = psi[..n / 2].iter().map(|z| z.norm_sqr()).sum::<f64>()
                + if n % 2 == 1 {
                    psi[n / 2].norm_sqr() / 2.
                } else {
                    0.
                };
            d.point("left probability", t as f64 * s.step, left);
            err = err.max((psi.iter().map(|z| z.norm_sqr()).sum::<f64>() - 1.).abs());
        }
    }
    d.add("norm_error", err);
    require(err < 1e-8, "midpoint norm loss")?;
    d.add(
        "measured_period",
        period(&d.curves["left probability"], 0.5)?,
    );
    Ok(d)
}
pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let empty = rows.iter().filter(|r| r["height"] == 0.);
    let p = empty
        .clone()
        .next()
        .and_then(|r| power(r.curves["energy ladder"].iter().take(4).copied()));
    let width = power(empty.map(|r| (r["length"], r["energy_1"])));
    Ok((
        json!({"mode_exponent":p,"length_exponent":width,"period_ratio":r["measured_period"]/r["predicted_period"]}),
        [
            (
                "Stationary states",
                "Position",
                "Amplitude",
                vec![
                    ("Even".into(), r.curves["eigenfunction 0"].clone()),
                    ("Odd".into(), r.curves["eigenfunction 1"].clone()),
                ],
            ),
            trace(r, "left probability", "Time", "Probability"),
        ],
    ))
}
