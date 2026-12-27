staged_math::stencil! {
    parameters Diffusion { ratio: Real }
    state Cell { temperature: Real }

    /// One forward Euler step with ratio D dt / dx².
    fn advance(site: Site, p: &Diffusion) -> Cell {
        let left = site.left.temperature;
        let center = site.center.temperature;
        let right = site.right.temperature;

        let laplacian = left + right - 2. * center;
        let temperature = center + p.ratio * laplacian;
        Cell { temperature }
    }
}

/// Fourier amplification of one discrete mode over a time step.
fn amplification(method: &str, z: Real) -> Real {
    match method {
        "forward" => 1. - z,
        "midpoint" => (1. - z / 2.) / (1. + z / 2.),
        _ => (-z).exp(),
    }
}

/// An alternating field changes only in amplitude. Evaluate that scalar
/// recurrence independently of the grid, its edge policy and the executor.
fn check_alternating(s: &Settings<Real>, field: &[Real], d: &mut Data) -> Result<()> {
    let multiplier = 1. - 4. * s.ratio;
    let amplitude = (0..s.steps).fold(1., |a, _| a * multiplier);
    let limit = (8. * s.steps as Real * Real::EPSILON).clamp(1e-10, 0.01);
    let mut error = Real::default();
    for (i, &actual) in field.iter().enumerate() {
        let expected = if (i + s.mode).is_multiple_of(2) {
            amplitude
        } else {
            -amplitude
        };
        let difference = (actual - expected).abs();
        require(
            difference < limit * (1. + expected.abs()),
            "alternating field mismatch",
        )?;
        error = error.max(difference);
    }
    d.add("field_limit", limit);
    d.add("field_error", error);
    Ok(())
}

pub(crate) fn solve(s: &Settings<Real>, experiment: Experiment<'_>) -> Result<Data> {
    let n = s.n;
    let a = s.length / n as Real;
    let dt = s.ratio * a * a;
    let q = TAU * s.mode as Real / s.length;
    let lambda = |j: usize| 4. * (PI * j as Real / n as Real).sin().powi(2) / a.powi(2);
    let factor = |j: usize| amplification(&s.method, dt * lambda(j));
    let x: Vec<_> = (0..n).map(|i| a * i as Real - s.length / 2.).collect();
    let initial: Vec<Real> = x
        .iter()
        .map(|x| {
            if s.mode == 0 {
                (-x * x / 0.5).exp()
            } else {
                (q * x).cos()
            }
        })
        .collect();
    let start = mean(&initial);
    let mut d = Data::default();
    let mut drift = Real::default();
    let mut observe = |d: &mut Data, step: usize, u: &[Real]| {
        let t = dt * step as Real;
        drift = drift.max((mean(u) - start).abs());
        let signal = if s.mode == 0 {
            x.iter().zip(u).map(|(x, y)| x * x * y).sum::<Real>() / u.iter().sum::<Real>()
        } else {
            x.iter()
                .zip(u)
                .map(|(x, y)| (x * q).cos() * y)
                .sum::<Real>()
                / if s.mode * 2 == n {
                    n as Real
                } else {
                    n as Real / 2.
                }
        };
        d.point("signal", t, signal);
        if step.is_multiple_of((s.steps / 8).max(1)) {
            for (&a, &b) in x.iter().zip(u) {
                d.point(&format!("temperature step {step}"), a, b);
            }
        }
    };
    observe(&mut d, 0, &initial);
    if s.method == "forward" {
        let diffusion = Diffusion { ratio: s.ratio };
        let mut run = experiment.start(diffusion, initial)?;
        for step in 1..=s.steps {
            run.advance(1)?;
            let sample = run.sample()?;
            let temperature = Cell::view(&sample).temperature;
            observe(&mut d, step, temperature);
            if step == s.steps && 2 * s.mode == n {
                check_alternating(s, temperature, &mut d)?;
            }
        }
    } else {
        // Midpoint and exact propagation act independently on each Fourier mode.
        let mut plan = experiment.fourier(n)?;
        let factors: Vec<_> = (0..n).map(factor).collect();
        let mut coef: Vec<_> = initial.iter().map(|&t| Complex::new(t, 0.)).collect();
        plan.forward(&mut coef)?;
        for step in 1..=s.steps {
            let mut signal: Vec<_> = coef
                .iter()
                .zip(&factors)
                .map(|(z, factor)| *z * factor.powf(step as Real))
                .collect();
            plan.inverse(&mut signal)?;
            let temperature: Vec<_> = signal.iter().map(|z| z.re).collect();
            observe(&mut d, step, &temperature);
        }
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
    d.add("steps", s.steps as Real);
    if s.mode != 0 {
        let multiplier_limit = (4. * n as Real * Real::EPSILON).clamp(1e-10, 0.001);
        d.add("multiplier_limit", multiplier_limit);
        require(
            (g - factor(s.mode)).abs() < multiplier_limit,
            "incorrect heat multiplier",
        )?;
    }
    Ok(d)
}

#[test]
fn constant_gradient_has_zero_diffusion() {
    let site = Site {
        left: Cell { temperature: 2. },
        center: Cell { temperature: 4. },
        right: Cell { temperature: 6. },
    };
    let next = advance(site, &Diffusion { ratio: 0.25 });
    assert_eq!(next.temperature, 4.);
}
