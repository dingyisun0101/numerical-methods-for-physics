staged_math::stencil! {
    parameters Dynamics { stiffness: Real, mass: Real, dt: Real }
    state Phase { position: Real, velocity: Real }

    /// Symplectic Euler kicks the velocity before drifting the position.
    fn advance(site: Site, p: &Dynamics) -> Phase {
        let extension = 2. * site.center.position - (site.left.position + site.right.position);
        let acceleration = staged_physics::spring_force(p.stiffness, extension) / p.mass;
        let velocity = site.center.velocity + p.dt * acceleration;
        let position = site.center.position + p.dt * velocity;
        Phase { position, velocity }
    }
}

/// A unit displacement with the uniform translation mode removed.
fn pulse(site: usize, origin: usize, n: usize) -> Real {
    Real::from(site == origin) - 1. / n as Real
}

/// Superpose positive-frequency modes to form a traveling packet.
fn wave_packet(n: usize) -> impl Fn(usize) -> (Complex, Complex) {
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
    move |i| {
        let mut z = Complex::default();
        let mut w = z;
        for &(q, omega, a) in &modes {
            let f = phase(q * (i as Real - n as Real / 4.)) * a;
            z += f;
            w += f * Complex::new(0., -omega);
        }
        (z, w)
    }
}

/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    experiment: Experiment<'_>,
    mut fourier: FourierPlan<Real>,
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
    let mut translation_error = Real::default();
    let dynamics = Dynamics {
        stiffness: 1.,
        mass: 1.,
        dt: h,
    };
    let mut state = experiment.start(dynamics)?;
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
            let snapshot = state.sample()?;
            let x = experiment.displacements(&snapshot);
            let t = step as Real * h;
            if s.translated_pulses {
                for i in 0..n {
                    for shift in 1..n {
                        let reference = x.pulse((i + n - shift) % n, 0);
                        let shifted = x.pulse(i, shift);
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
                let val: Real = b.iter().enumerate().map(|(i, w)| x.pulse(i, 0) * w).sum();
                signals[j].push((t, val));
            }
            if t < n as Real * 0.42 {
                let z: Complex = (0..n)
                    .map(|i| phase(TAU * i as Real / n as Real) * x.packet_power(i))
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
                        x.pulse(i, 0),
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
        let mut powers: Vec<_> = series.iter().map(|p| Complex::new(p.1, 0.)).collect();
        fourier.forward(&mut powers)?;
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

#[test]
fn kick_precedes_drift() {
    let dynamics = Dynamics {
        stiffness: 4.,
        mass: 2.,
        dt: 0.25,
    };
    let site = Site {
        left: Phase {
            position: 1.,
            velocity: -2.,
        },
        center: Phase {
            position: 2.,
            velocity: 0.5,
        },
        right: Phase {
            position: 0.,
            velocity: 1.,
        },
    };
    // Acceleration is -6. The new velocity determines this step's displacement.
    let next = advance(site, &dynamics);
    assert_eq!(
        next,
        Phase {
            position: 1.75,
            velocity: -1.
        }
    );
}
