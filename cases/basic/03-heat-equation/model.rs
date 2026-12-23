//! Periodic heat equation. The discrete Fourier basis diagonalizes the cyclic solve.
use crate::common::*;
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    n: usize,
    length: f64,
    ratio: f64,
    mode: usize,
    steps: usize,
    method: String,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (16..=1024).contains(&self.n)
                && self.length > 0.
                && self.mode <= self.n / 2
                && self.ratio > 0.
                && self.steps >= 4
                && matches!(self.method.as_str(), "forward" | "midpoint" | "exact"),
            "invalid diffusion study",
        )
    }
}
/// The alternating mode is an eigenvector of the periodic forward stencil.
/// Propagate its known multiplier on a scalar field independently of the stencil.
fn alternating_field(s: &Settings, ctx: &ExecutionContext) -> Result<Vec<f64>> {
    use staged_math::prelude::*;
    let lattice = CartesianLattice::declare([Axis::with_length(s.n)?], [true])?;
    let mut field = Field::declare(lattice, [])?.with_representation::<f64>()?;
    field.with_initializer(
        (0..s.n)
            .map(|i| {
                if (i + s.mode).is_multiple_of(2) {
                    1.0_f64
                } else {
                    -1.
                }
            })
            .collect::<Vec<_>>(),
    )?;
    let mut factor = Scalar::declare()?;
    factor.with_initializer(1. - 4. * s.ratio)?;
    let scale = (&mut field)
        .scalar_multiplication(&factor)
        .write_result_to(ThisObject)?;
    let mut run = UpdatePlan::ordered((scale,)).prepare(ctx)?.instantiate()?;
    for _ in 0..s.steps {
        run.execute()?;
    }
    Ok(run.observe(&field)?.native_values::<f64>()?.to_vec())
}

pub fn solve(s: &Settings, _: u64, ctx: &ExecutionContext) -> Result<Data> {
    let n = s.n;
    let a = s.length / n as f64;
    let dt = s.ratio * a * a;
    let q = TAU * s.mode as f64 / s.length;
    let lambda = |j: usize| 4. * (PI * j as f64 / n as f64).sin().powi(2) / a.powi(2);
    let factor = |j: usize| {
        let z = dt * lambda(j);
        match s.method.as_str() {
            "forward" => 1. - z,
            "midpoint" => (1. - z / 2.) / (1. + z / 2.),
            _ => (-z).exp(),
        }
    };
    let factors: Vec<_> = (0..n).map(factor).collect();
    let x: Vec<_> = (0..n).map(|i| a * i as f64 - s.length / 2.).collect();
    let mut u: Vec<_> = x
        .iter()
        .map(|x| {
            if s.mode == 0 {
                (-x * x / 0.5).exp()
            } else {
                (q * x).cos()
            }
        })
        .collect();
    let start = mean(&u);
    let coef = transform(u.iter().map(|&t| Complex::new(t, 0.)).collect(), false, ctx)?;
    let mut d = Data::default();
    let mut drift = 0f64;
    for step in 0..=s.steps {
        if step > 0 {
            if s.method == "forward" {
                u = (0..n)
                    .map(|i| u[i] + s.ratio * (u[(i + n - 1) % n] + u[(i + 1) % n] - 2. * u[i]))
                    .collect();
            } else {
                // A fixed diagonal factorization applied to every mode.
                u = transform(
                    coef.iter()
                        .enumerate()
                        .map(|(j, z)| *z * factors[j].powf(step as f64))
                        .collect(),
                    true,
                    ctx,
                )?
                .iter()
                .map(|z| z.re)
                .collect();
            }
        }
        let t = dt * step as f64;
        drift = drift.max((mean(&u) - start).abs());
        let signal = if s.mode == 0 {
            x.iter().zip(&u).map(|(x, y)| x * x * y).sum::<f64>() / u.iter().sum::<f64>()
        } else {
            x.iter()
                .zip(&u)
                .map(|(x, y)| (x * q).cos() * y)
                .sum::<f64>()
                / if s.mode * 2 == n {
                    n as f64
                } else {
                    n as f64 / 2.
                }
        };
        d.point("signal", t, signal);
        if step % (s.steps / 8).max(1) == 0 {
            for (&a, &b) in x.iter().zip(&u) {
                d.point(&format!("temperature step {step}"), a, b);
            }
        }
    }
    if s.method == "forward" && 2 * s.mode == n {
        let reference = alternating_field(s, ctx)?;
        let mut error = 0.0_f64;
        for (actual, expected) in u.iter().zip(reference) {
            let difference = (actual - expected).abs();
            require(
                difference < 1e-10 * (1. + expected.abs()),
                "alternating field mismatch",
            )?;
            error = error.max(difference);
        }
        d.add("field_error", error);
    }
    let y = &d.curves["signal"];
    let g = y[1].1 / y[0].1;
    let slope = if s.mode == 0 {
        fit(y)
    } else {
        fit(&y
            .iter()
            .filter(|p| p.1.abs() > 1e-9)
            .map(|p| (p.0, p.1.abs().ln()))
            .collect::<Points>())
    }
    .ok_or("unresolved decay")?
    .0;
    let rate = if s.mode == 0 { 0. } else { -slope };
    d.add(
        "D",
        if s.mode == 0 {
            slope / 2.
        } else {
            rate / lambda(s.mode)
        },
    );
    d.add("q", q);
    d.add("rate", rate);
    d.add("ratio", s.ratio);
    d.add("mean_drift", drift);
    d.add("one_step", g);
    d.add("expected", factor(s.mode));
    d.add("h", dt);
    d.add("dx", a);
    d.add("steps", s.steps as f64);
    if s.mode != 0 {
        require(
            (g - factor(s.mode)).abs() < 1e-10,
            "incorrect heat multiplier",
        )?;
    }
    Ok(d)
}
pub fn analyze(rows: &[Data]) -> Analysis {
    let law = |cap: f64| {
        power(
            rows.iter()
                .filter(|r| r["q"] <= cap)
                .map(|r| (r["q"], r["rate"])),
        )
    };
    let first = &rows[0];
    let signal = if rows.len() == 3
        && rows
            .iter()
            .all(|r| r["h"] == first["h"] && r["q"] == first["q"] && r["dx"] == first["dx"])
    {
        (
            "Cooling",
            "Time",
            "Contrast",
            rows.iter()
                .map(|r| (format!("D = {:.6}", r["D"]), r.curves["signal"].clone()))
                .collect(),
        )
    } else {
        trace(
            first,
            "signal",
            "Time",
            if first["q"] == 0. {
                "Variance"
            } else {
                "Contrast"
            },
        )
    };
    Ok((
        json!({"dynamic_exponent":law(10.),"low_q_exponent":law(1.3),"diffusivity":rows.iter().map(|r|r["D"]).collect::<Vec<_>>()}),
        [
            signal,
            trace(
                first,
                "temperature step 0",
                "Position",
                "Initial temperature",
            ),
        ],
    ))
}
