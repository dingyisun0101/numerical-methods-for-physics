/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    fields: Fields,
    s: &Settings<Real>,
    _: u64,
    ctx: &dyn Executor,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let (n, h) = (s.n, s.step);
    let mut k: Vec<Real> = vec![0.; n * n];

    for i in 0..n {
        k[i * n + i] = 2.;
        for j in [(i + 1) % n, (i + n - 1) % n] {
            k[i * n + j] = -1.;
        }
    }
    let eigen = spectrum(&k, n)?;
    let mut d = Data::default();
    let mut residual = Real::default();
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
            (i as Real + 0.5) / 6.,
            *count as Real * 6. / n as Real,
        );
    }
    let mode_limit = (32. * (n as Real).sqrt() * Real::EPSILON).max(1e-9);
    d.add("mode_limit", mode_limit);
    require(
        residual < mode_limit && eigen[0].0.abs() < mode_limit,
        "invalid normal modes",
    )?;
    d.add("eigen_residual", residual);
    d.add("n", n as Real);
    d.add("h", h);
    // Columns 0..3 hold the original experiment. Each remaining column
    // solves the same initial value problem shifted by one more site.
    let columns = if s.translated_pulses { n + 2 } else { 3 };
    let mut translation_error = Real::default();
    let mut u = vec![];
    let mut v = vec![];
    // Columns 1 and 2 form a complex traveling packet.
    let carrier = n / 4;
    let modes: Vec<_> = (1..n / 2)
        .map(|j| {
            let q = TAU * j as Real / n as Real;
            (
                q,
                2. * (q / 2.).sin(),
                (-0.5 * ((j as Real - carrier as Real) / 1.35).powi(2)).exp(),
            )
        })
        .collect();
    for i in 0..n {
        let mut z = Complex::default();
        let mut w = z;
        for &(q, omega, a) in &modes {
            let f = phase(q * (i as Real - n as Real / 4.)) * a;
            z += f;
            w += f * Complex::new(0., -omega);
        }
        u.extend([Real::from(i == 0) - 1. / n as Real, z.re, z.im]);
        v.extend([0., w.re, w.im]);
        for shift in 1..columns - 2 {
            u.push(Real::from(i == shift) - 1. / n as Real);
            v.push(0.);
        }
    }
    // Store a position plane followed by a velocity plane. Every column
    // has periodic neighbors along the site axis only.
    let size = n * columns;
    let mut field = fields.real([2, n, columns])?;
    let mut inputs = Inputs::new();
    u.extend(v);
    inputs.bind_shaped(&field, [2, n, columns], u)?;
    use staged_physics::{Mass, Stiffness, TimeStep, periodic};
    let program = periodic::program(
        &mut field,
        Mass(1.),
        Stiffness(1.),
        TimeStep(h),
        periodic::Euler::Symplectic,
    )?;
    let mut state = ctx.start(&program, &inputs)?;
    let basis: Vec<Vec<_>> = (1..=n / 2)
        .map(|j| {
            (0..n)
                .map(|i| (TAU * (i * j) as Real / n as Real).cos())
                .collect()
        })
        .collect();
    let mut signals = vec![vec![]; n / 2];
    for step in (0..s.steps).step_by(s.stride) {
        if step > 0 && (step / s.stride).is_multiple_of(32) {
            progress().await;
        }
        {
            let obs = state.state().observe(&field)?;
            let x = &obs[..size];
            let t = step as Real * h;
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
                let val: Real = b.iter().enumerate().map(|(i, w)| x[columns * i] * w).sum();
                signals[j].push((t, val));
            }
            if t < n as Real * 0.42 {
                let z: Complex = (0..n)
                    .map(|i| {
                        phase(TAU * i as Real / n as Real)
                            * (x[columns * i + 1].powi(2) + x[columns * i + 2].powi(2))
                    })
                    .sum();
                d.point(
                    "packet center",
                    t,
                    z.arg().rem_euclid(TAU) * n as Real / TAU,
                );
            }
            if step % (s.steps / 16).max(1) == 0 {
                for i in 0..n {
                    d.point(
                        &format!("displacement step {step}"),
                        i as Real,
                        x[columns * i],
                    );
                }
            }
        }
        state.advance(s.stride as u64)?;
    }
    if s.translated_pulses {
        require(translation_error < 1e-8, "translated pulses disagree")?;
        d.add("pulse_origins", n as Real);
        d.add("translation_error", translation_error);
    }
    let mut slope = vec![];
    let resolution = TAU / (s.steps as Real * h);
    for (j, series) in signals.iter().enumerate() {
        let q = TAU * (j + 1) as Real / n as Real;
        let powers = transform(
            fields,
            series.iter().map(|p| Complex::new(p.1, 0.)).collect(),
            false,
        )?;
        let peak = (1..=powers.len() / 2)
            .max_by(|&a, &b| powers[a].norm_sqr().total_cmp(&powers[b].norm_sqr()))
            .unwrap();
        for (i, z) in powers.iter().enumerate().take(powers.len() / 2 + 1) {
            d.point(
                &format!("power mode {}", j + 1),
                i as Real * resolution,
                z.norm_sqr(),
            );
        }
        let omega = TAU / period(series, 0.)?;
        d.point("dispersion", q, omega);
        d.point("spectral peak", q, peak as Real * resolution);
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
