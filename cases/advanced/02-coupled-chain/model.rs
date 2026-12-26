//! Unit spacing, mass and spring constant on a periodic chain.
use crate::common::*;

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    n: usize,
    step: f64,
    steps: usize,
    stride: usize,
    /// Include a pulse from every possible source site in the same update.
    #[serde(default)]
    translated_pulses: bool,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (16..=512).contains(&self.n)
                && self.n.is_multiple_of(4)
                && self.step > 0.
                && self.step < 1.
                && self.stride > 0
                && self.steps >= self.stride * 16
                && self.steps.is_multiple_of(self.stride),
            "invalid chain resolution",
        )
    }
}
/// Compute one result, yielding between complete numerical blocks.
pub async fn solve(s: &Settings, _: u64, ctx: &dyn Executor) -> Result<Data> {
    let (n, h) = (s.n, s.step);
    let mut k = vec![0.; n * n];

    for i in 0..n {
        k[i * n + i] = 2.;
        for j in [(i + 1) % n, (i + n - 1) % n] {
            k[i * n + j] = -1.;
        }
    }
    let eigen = spectrum(&k, n)?;
    let mut d = Data::default();
    let mut residual = 0f64;
    let mut bins = [0usize; 12];
    for (l, v) in &eigen {
        for i in 0..n {
            residual = residual.max(((2. - l) * v[i] - v[(i + 1) % n] - v[(i + n - 1) % n]).abs());
        }
        bins[((l.max(0.).sqrt() * 6.) as usize).min(11)] += 1;
    }
    for (i, count) in bins.iter().enumerate() {
        d.point(
            "density of states",
            (i as f64 + 0.5) / 6.,
            *count as f64 * 6. / n as f64,
        );
    }
    require(
        residual < 1e-9 && eigen[0].0.abs() < 1e-9,
        "invalid normal modes",
    )?;
    d.add("eigen_residual", residual);
    d.add("n", n as f64);
    d.add("h", h);
    // Columns 0..3 hold the original experiment. Each remaining column
    // solves the same initial value problem shifted by one more site.
    let columns = if s.translated_pulses { n + 2 } else { 3 };
    let mut translation_error = 0.0_f64;
    let mut u = vec![];
    let mut v = vec![];
    // Columns 1 and 2 form a complex traveling packet.
    let carrier = n / 4;
    let modes: Vec<_> = (1..n / 2)
        .map(|j| {
            let q = TAU * j as f64 / n as f64;
            (
                q,
                2. * (q / 2.).sin(),
                (-0.5 * ((j as f64 - carrier as f64) / 1.35).powi(2)).exp(),
            )
        })
        .collect();
    for i in 0..n {
        let mut z = Complex::default();
        let mut w = z;
        for &(q, omega, a) in &modes {
            let f = phase(q * (i as f64 - n as f64 / 4.)) * a;
            z += f;
            w += f * Complex::new(0., -omega);
        }
        u.extend([f64::from(i == 0) - 1. / n as f64, z.re, z.im]);
        v.extend([0., w.re, w.im]);
        for shift in 1..columns - 2 {
            u.push(f64::from(i == shift) - 1. / n as f64);
            v.push(0.);
        }
    }
    // Store a position plane followed by a velocity plane. Every column
    // has periodic neighbors along the site axis only.
    let size = n * columns;
    let mut field = Field::<f64>::new([2, n, columns])?;
    let mut inputs = Inputs::new();
    u.extend(v);
    inputs.bind_shaped(&field, [2, n, columns], u)?;
    let step = Transition::ordered(&mut field, |mut dst| {
        dst.update("periodic kick and drift", move |old, out| {
            let (q, v) = old.split_at(size);
            let (next_q, next_v) = out.split_at_mut(size);
            for j in 0..size {
                let a = q[(j + size - columns) % size] + q[(j + columns) % size] - 2. * q[j];
                next_v[j] = v[j] + h * a;
                next_q[j] = q[j] + h * next_v[j];
            }
            Ok(())
        })
    })?;
    let program = Program::declare().transition(step);
    #[cfg(feature = "cuda")]
    let program = crate::cuda::periodic(program, &field, n, columns, h)?;
    let mut state = ctx.start(&program, &inputs)?;
    let basis: Vec<Vec<_>> = (1..=n / 2)
        .map(|j| {
            (0..n)
                .map(|i| (TAU * (i * j) as f64 / n as f64).cos())
                .collect()
        })
        .collect();
    let mut signals = vec![vec![]; n / 2];
    for step in (0..s.steps).step_by(s.stride) {
        if step > 0 && (step / s.stride).is_multiple_of(32) {
            crate::execution::boundary().await;
        }
        {
            let obs = state.state().observe(&field)?;
            let x = &obs[..size];
            let t = step as f64 * h;
            if s.translated_pulses {
                for i in 0..n {
                    for shift in 1..n {
                        let reference = x[columns * ((i + n - shift) % n)];
                        let shifted = x[columns * i + 2 + shift];
                        require(
                            shifted.is_finite() && reference.is_finite(),
                            "nonfinite pulse",
                        )?;
                        translation_error = translation_error.max((shifted - reference).abs());
                    }
                }
                d.point("maximum translation error", t, translation_error);
            }
            for (j, b) in basis.iter().enumerate() {
                let val: f64 = b.iter().enumerate().map(|(i, w)| x[columns * i] * w).sum();
                signals[j].push((t, val));
            }
            if t < n as f64 * 0.42 {
                let z: Complex = (0..n)
                    .map(|i| {
                        phase(TAU * i as f64 / n as f64)
                            * (x[columns * i + 1].powi(2) + x[columns * i + 2].powi(2))
                    })
                    .sum();
                d.point("packet center", t, z.arg().rem_euclid(TAU) * n as f64 / TAU);
            }
            if step % (s.steps / 16).max(1) == 0 {
                for i in 0..n {
                    d.point(
                        &format!("displacement step {step}"),
                        i as f64,
                        x[columns * i],
                    );
                }
            }
        }
        state.advance(s.stride as u64)?;
    }
    if s.translated_pulses {
        require(translation_error < 1e-8, "translated pulses disagree")?;
        d.add("pulse_origins", n as f64);
        d.add("translation_error", translation_error);
    }
    let mut slope = vec![];
    let resolution = TAU / (s.steps as f64 * h);
    for (j, series) in signals.iter().enumerate() {
        let q = TAU * (j + 1) as f64 / n as f64;
        let powers = transform(
            series.iter().map(|p| Complex::new(p.1, 0.)).collect(),
            false,
        )?;
        let peak = (1..=powers.len() / 2)
            .max_by(|&a, &b| powers[a].norm_sqr().total_cmp(&powers[b].norm_sqr()))
            .unwrap();
        for (i, z) in powers.iter().enumerate().take(powers.len() / 2 + 1) {
            d.point(
                &format!("power mode {}", j + 1),
                i as f64 * resolution,
                z.norm_sqr(),
            );
        }
        let omega = TAU / period(series, 0.)?;
        d.point("dispersion", q, omega);
        d.point("spectral peak", q, peak as f64 * resolution);
        d.point("eigenfrequency", q, eigen[2 * j + 1].0.max(0.).sqrt());
        d.point("analytic", q, 2. * (q / 2.).sin());
        if j < 3 {
            slope.push((q, omega));
        }
    }
    d.add("frequency_bin", resolution);
    d.add("sound_speed", fit(&slope).ok_or("no sound fit")?.0);
    d.add(
        "group_velocity",
        fit(&d.curves["packet center"]).ok_or("no packet fit")?.0,
    );
    d.add("group_reference", (PI / 4.).cos());
    Ok(d)
}
pub fn analyze(rows: &[Data]) -> Analysis {
    let r = rows.last().unwrap();
    Ok((
        json!({"sound_speed":r["sound_speed"],"group_velocity":r["group_velocity"],"reference_speed":1.0}),
        [
            (
                "Dispersion",
                "Wave number",
                "Angular frequency",
                ["analytic", "spectral peak", "dispersion", "eigenfrequency"]
                    .map(|k| (k.to_owned(), r.curves[k].clone()))
                    .to_vec(),
            ),
            trace(r, "density of states", "Angular frequency", "Density"),
        ],
    ))
}
