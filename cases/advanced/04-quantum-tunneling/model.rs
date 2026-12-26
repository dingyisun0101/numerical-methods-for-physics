//! Split propagation with a periodic discrete Laplacian and a rectangular barrier.
use crate::common::*;
use staged_math::fourier::{Direction, transform as fft};

/// One local phase, composed with the two reusable Fourier transitions below.
fn rotate(psi: &mut Field<Complex>, phase: &Field<Complex>) -> Result<Transition> {
    Ok(Transition::ordered(psi, |mut dst| {
        dst.update_with("phase rotation", phase, |old, phase, out| {
            for ((z, b), a) in out.iter_mut().zip(phase).zip(old) {
                *z = *a * *b;
            }
            Ok(())
        })
    })?)
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    n: usize,
    dx: f64,
    step: f64,
    steps: usize,
    k: f64,
    sigma: f64,
    width: f64,
    height: f64,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            self.n >= 128
                && self.n.is_multiple_of(2)
                && self.n as f64 * self.dx >= 192.
                && self.k > 0.
                && self.k * self.dx < PI
                && self.step > 0.
                && self.steps >= 40
                && self.width >= 0.
                && self.height >= 0.
                && self.sigma > 0.,
            "invalid scattering grid",
        )
    }
}
fn stationary(e: f64, v: f64, b: f64) -> f64 {
    if v == 0. || b == 0. {
        return 1.;
    }
    if e <= 0. {
        return 0.;
    }
    let z = (2. * (e - v).abs()).sqrt() * b;
    let ratio = if z < 1e-7 {
        2. * b * b
    } else {
        (if e > v { z.sin() } else { z.sinh() }).powi(2) / (e - v).abs()
    };
    (1. + v * v * ratio / (4. * e)).recip()
}
/// Compute one result, yielding between complete numerical blocks.
pub async fn solve(s: &Settings, _: u64, ctx: &dyn Executor) -> Result<Data> {
    let (n, a, h) = (s.n, s.dx, s.step);
    let mut d = Data::default();
    let x: Vec<_> = (0..n)
        .map(|i| a * (i as f64 - n as f64 / 2. + 0.5))
        .collect();
    let mom = |i: usize| {
        TAU * (if i <= n / 2 {
            i as f64
        } else {
            i as f64 - n as f64
        }) / (n as f64 * a)
    };
    let energy = |i: usize| (1. - (mom(i) * a).cos()) / a.powi(2);
    let mut initial: Vec<_> = x
        .iter()
        .map(|&x| phase(s.k * x) * (-(x + 38.).powi(2) / (4. * s.sigma.powi(2))).exp())
        .collect();
    let norm = (a * initial.iter().map(|v| v.norm_sqr()).sum::<f64>()).sqrt();
    for v in &mut initial {
        *v /= norm;
    }
    let spec = transform(initial.clone(), false)?;
    let (mut neg, mut high, mut avg) = (0., 0., 0.);
    for (i, v) in spec.iter().enumerate() {
        let w = v.norm_sqr() * a / n as f64;
        if mom(i) < 0. {
            neg += w;
        } else {
            if energy(i) > s.height {
                high += w;
            }
            avg += w * stationary(mom(i).powi(2) / 2., s.height, s.width);
        }
    }
    // For small validation grids, diagonalize an independently assembled cyclic
    // Hamiltonian. This checks the phase and the potential half steps together.
    let reference = if n <= 160 && s.height > 0. {
        let mut matrix = vec![0.; n * n];
        for (i, &q) in x.iter().enumerate() {
            matrix[i * n + i] = a.powi(-2)
                + if (0.0..s.width).contains(&q) {
                    s.height
                } else {
                    0.
                };
            for j in [(i + n - 1) % n, (i + 1) % n] {
                matrix[i * n + j] = -0.5 / a.powi(2);
            }
        }
        let mut exact = vec![Complex::default(); n];
        for (e, v) in spectrum(&matrix, n)? {
            let projection = v
                .iter()
                .zip(&initial)
                .fold(Complex::default(), |sum, (&u, &z)| sum + z * u);
            let weight = projection * phase(-h * s.steps as f64 * e);
            for (z, u) in exact.iter_mut().zip(v) {
                *z += weight * u;
            }
        }
        Some(exact)
    } else {
        None
    };
    let mut psi = Field::new([n])?;
    let half = Field::new([n])?;
    let kinetic = Field::new([n])?;
    let mut inputs = Inputs::new();
    inputs.bind(&psi, initial)?;
    inputs.bind(
        &half,
        x.iter()
            .map(|&q| {
                phase(if (0.0..s.width).contains(&q) {
                    -s.height * h / 2.
                } else {
                    0.
                })
            })
            .collect::<Vec<_>>(),
    )?;
    inputs.bind(
        &kinetic,
        (0..n).map(|i| phase(-h * energy(i))).collect::<Vec<_>>(),
    )?;
    let program = Program::declare()
        .transition(rotate(&mut psi, &half)?)
        .transition(fft(&mut psi, Direction::Forward, Normalization::Inverse)?)
        .transition(rotate(&mut psi, &kinetic)?)
        .transition(fft(&mut psi, Direction::Inverse, Normalization::Inverse)?)
        .transition(rotate(&mut psi, &half)?);
    #[cfg(feature = "cuda")]
    let program = crate::cuda::wave_packet(program, &psi, &half, &kinetic, n)?;
    let mut state = ctx.start(&program, &inputs)?;
    let mut worst = 0f64;
    let mut previous = 0;
    for t in (0..s.steps).step_by(s.steps / 40).chain([s.steps]) {
        if t > 0 {
            crate::execution::boundary().await;
        }
        if t > previous {
            state.advance((t - previous) as u64)?;
        }
        previous = t;
        let obs = state.state().observe(&psi)?;
        let wave = &obs[..];
        let mut probs = [0.; 3];
        let mut edge = 0.;
        for (&q, v) in x.iter().zip(wave) {
            let w = v.norm_sqr();
            probs[usize::from(q >= 0.) + usize::from(q >= s.width)] += a * w;
            if q.abs() > n as f64 * a / 2. - 5. {
                edge += a * w;
            }
            if t == 0 || t == s.steps || t == s.steps / 2 {
                d.point(&format!("density step {t}"), q, w);
            }
        }
        worst = worst.max((probs.iter().sum::<f64>() - 1.).abs());
        for (name, p) in ["R", "B", "T"].into_iter().zip(probs) {
            d.point(name, t as f64 * h, p);
            d.add(name, p);
        }
        d.point("boundary mass", t as f64 * h, edge);
        if t == s.steps {
            if let Some(exact) = &reference {
                let error = (a * wave
                    .iter()
                    .zip(exact)
                    .map(|(&z, &y)| (z - y).norm_sqr())
                    .sum::<f64>())
                .sqrt();
                d.add("eigenmode_error", error);
            }
            let transmitted = transform(
                wave.iter()
                    .zip(&x)
                    .map(|(&z, &q)| if q >= s.width { z } else { Complex::default() })
                    .collect(),
                false,
            )?;
            d.add(
                "outgoing_above_barrier",
                transmitted
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| energy(*i) > s.height)
                    .map(|(_, z)| z.norm_sqr() * a / n as f64)
                    .sum(),
            );
            if s.height == 0. {
                let exact = transform(
                    spec.iter()
                        .enumerate()
                        .map(|(i, z)| *z * phase(-h * t as f64 * energy(i)))
                        .collect(),
                    true,
                )?;
                let err = (a * wave
                    .iter()
                    .zip(exact)
                    .map(|(z, y)| (*z - y).norm_sqr())
                    .sum::<f64>())
                .sqrt();
                require(err < 1e-7, "free propagation phase mismatch")?;
                d.add("phase_error", err);
            }
        }
    }
    let tail = &d.curves["T"];
    d.add(
        "plateau_change",
        (tail.last().unwrap().1 - tail[tail.len() - 4].1).abs(),
    );
    d.add("width", s.width);
    d.add("sigma", s.sigma);
    d.add("energy", s.k.powi(2) / 2.);
    d.add("height", s.height);
    d.add("negative_momentum", neg);
    d.add("incident_above_barrier", high);
    d.add("continuum_average", avg);
    d.add("norm_error", worst);
    require(worst < 1e-7, "scattering probability lost")?;
    Ok(d)
}
pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let opaque: Points = rows
        .iter()
        .filter(|r| {
            r["width"] >= 1.5
                && r["energy"] < r["height"]
                && r["T"] > 1e-10
                && r["incident_above_barrier"] < 0.1 * r["T"]
                && r["plateau_change"] < 0.05 * r["T"]
        })
        .map(|r| (r["width"], r["T"].ln()))
        .collect();
    let energy_scan = rows.iter().any(|a| a["energy"] != r["energy"]);
    let transmission = if energy_scan {
        let mut widths: Vec<_> = rows.iter().map(|a| a["sigma"]).collect();
        widths.sort_by(f64::total_cmp);
        widths.dedup();
        let mut peaks = vec![];
        let mut lines = vec![];
        for width in widths {
            let mut group: Vec<_> = rows.iter().filter(|a| a["sigma"] == width).collect();
            group.sort_by(|a, b| a["energy"].total_cmp(&b["energy"]));
            for w in group.windows(3) {
                if w[1]["T"] > w[0]["T"] && w[1]["T"] > w[2]["T"] {
                    peaks.push(json!({"sigma":width,"energy":w[1]["energy"],"T":w[1]["T"],"bracket":[w[0]["energy"],w[2]["energy"]]}));
                }
            }
            for (label, key) in [("Packet", "T"), ("Continuum", "continuum_average")] {
                lines.push((
                    format!("{label} sigma = {width}"),
                    group.iter().map(|a| (a["energy"], a[key])).collect(),
                ));
            }
        }
        (
            json!({"sampled_maxima":peaks}),
            ("Transmission", "Incident energy", "Probability", lines),
        )
    } else {
        let predicted = -2. * (2. * (r["height"] - r["energy"]).max(0.)).sqrt();
        (
            json!({"log_transmission_fit":fit(&opaque),"points":opaque.len(),"monochromatic_slope":predicted}),
            (
                "Transmission",
                "Barrier width",
                "Probability",
                vec![
                    ("Packet".into(), series(rows, "width", "T")),
                    (
                        "Continuum average".into(),
                        series(rows, "width", "continuum_average"),
                    ),
                ],
            ),
        )
    };
    Ok((
        transmission.0,
        [
            (
                "Scattering",
                "Time",
                "Probability",
                ["R", "B", "T"]
                    .map(|k| (k.to_owned(), r.curves[k].clone()))
                    .to_vec(),
            ),
            transmission.1,
        ],
    ))
}
