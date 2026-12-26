fn stationary(e: Real, v: Real, b: Real) -> Real {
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
pub(crate) async fn solve(
    fields: Fields,
    s: &Settings<Real>,
    _: u64,
    ctx: &dyn Executor,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let (n, a, h) = (s.n, s.dx, s.step);
    let mut d = Data::default();
    let x: Vec<_> = (0..n)
        .map(|i| a * (i as Real - n as Real / 2. + 0.5))
        .collect();
    let mom = |i: usize| {
        TAU * (if i <= n / 2 {
            i as Real
        } else {
            i as Real - n as Real
        }) / (n as Real * a)
    };
    let energy = |i: usize| (1. - (mom(i) * a).cos()) / a.powi(2);
    let mut initial: Vec<_> = x
        .iter()
        .map(|&x| phase(s.k * x) * (-(x + 38.).powi(2) / (4. * s.sigma.powi(2))).exp())
        .collect();
    let norm = (a * initial.iter().map(|v| v.norm_sqr()).sum::<Real>()).sqrt();
    for v in &mut initial {
        *v /= norm;
    }
    let spec = transform(fields, initial.clone(), false)?;
    let (mut neg, mut high, mut avg) = (0., 0., 0.);
    for (i, v) in spec.iter().enumerate() {
        let w = v.norm_sqr() * a / n as Real;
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
            let weight = projection * phase(-h * s.steps as Real * e);
            for (z, u) in exact.iter_mut().zip(v) {
                *z += weight * u;
            }
        }
        Some(exact)
    } else {
        None
    };
    let mut psi = spectral::signal(fields, [n])?;
    let half = spectral::signal(fields, [n])?;
    let kinetic = spectral::signal(fields, [n])?;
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
    let program = spectral::program(
        &mut psi,
        &[
            Multiply(&half),
            Forward,
            Multiply(&kinetic),
            Inverse,
            Multiply(&half),
        ],
    )?;
    let mut state = ctx.start(&program, &inputs)?;
    // The split step applies two transforms per step. Bound accumulated roundoff.
    let norm_limit = (4. * s.steps as Real * Real::EPSILON).clamp(1e-7, 0.01);
    d.add("norm_limit", norm_limit);
    let mut worst = Real::default();
    let mut previous = 0;
    for t in (0..s.steps).step_by(s.steps / 40).chain([s.steps]) {
        if t > 0 {
            progress().await;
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
            if q.abs() > n as Real * a / 2. - 5. {
                edge += a * w;
            }
            if t == 0 || t == s.steps || t == s.steps / 2 {
                d.point(&format!("density step {t}"), q, w);
            }
        }
        worst = worst.max((probs.iter().sum::<Real>() - 1.).abs());
        for (name, p) in ["R", "B", "T"].into_iter().zip(probs) {
            d.point(name, t as Real * h, p);
            d.add(name, p);
        }
        d.point("boundary mass", t as Real * h, edge);
        if t == s.steps {
            if let Some(exact) = &reference {
                let error = (a * wave
                    .iter()
                    .zip(exact)
                    .map(|(&z, &y)| (z - y).norm_sqr())
                    .sum::<Real>())
                .sqrt();
                d.add("eigenmode_error", error);
            }
            let transmitted = transform(
                fields,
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
                    .map(|(_, z)| z.norm_sqr() * a / n as Real)
                    .sum(),
            );
            if s.height == 0. {
                let exact = transform(
                    fields,
                    spec.iter()
                        .enumerate()
                        .map(|(i, z)| *z * phase(-h * t as Real * energy(i)))
                        .collect(),
                    true,
                )?;
                let err = (a * wave
                    .iter()
                    .zip(exact)
                    .map(|(z, y)| (*z - y).norm_sqr())
                    .sum::<Real>())
                .sqrt();
                require(err < norm_limit, "free propagation phase mismatch")?;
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
    require(worst < norm_limit, "scattering probability lost")?;
    Ok(d)
}
