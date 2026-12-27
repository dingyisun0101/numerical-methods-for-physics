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
fn amplification(method: Method, z: Real) -> Real {
    match method {
        Method::Forward => 1. - z,
        Method::Midpoint => (1. - z / 2.) / (1. + z / 2.),
        Method::Exact => (-z).exp(),
    }
}

/// An alternating field changes only in amplitude. Evaluate that scalar
/// recurrence independently of the grid, its edge policy and the executor.
fn check_alternating(s: &Settings<Real>, field: &Vector<Real>, d: &mut Data) -> Result<()> {
    let multiplier = 1. - 4. * s.ratio;
    let amplitude = (0..s.steps).fold(1., |a, _| a * multiplier);
    let limit = (8. * s.steps as Real * Real::EPSILON).clamp(1e-10, 0.01);
    let mut error = Real::default();
    for (i, &actual) in field.iter().enumerate() {
        let expected = if (i + s.n / 2).is_multiple_of(2) {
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

pub(crate) fn solve(s: &Settings<Real>, fields: Fields, ctx: &dyn Executor) -> Result<Data> {
    let n = s.n;
    use staged_math::calculus::{Grid, Nodes};
    let grid = Grid::uniform(
        "position",
        n,
        -s.length / 2.,
        s.length / 2.,
        Nodes::Periodic,
    )?;
    let a = grid.spacing();
    let dt = Positive::new(s.ratio * a * a)
        .map_err(|_| "unresolved thermal time step")?
        .value();
    let mode = match s.mode {
        Excitation::Mode(j) => Some(j),
        Excitation::Profile(Profile::Pulse) => None,
    };
    let q = mode.map(|j| TAU * j as Real / s.length);
    let lambda = |j: usize| 4. * (PI * j as Real / n as Real).sin().powi(2) / a.powi(2);
    let factor = |j: usize| amplification(s.method, dt * lambda(j));
    let x = grid.sample(|x| x);
    let initial = x.map(|&x| match q {
        Some(k) => (k * x).cos(),
        None => (-x * x / 0.5).exp(),
    });
    let start = initial.mean();
    let mut d = Data::default();
    let mut drift = Real::default();
    let mut observe = |d: &mut Data, step: usize, u: &Vector<Real>| -> Result<()> {
        let t = dt * step as Real;
        drift = drift.max((u.mean() - start).abs());
        let signal = match q {
            None => x.paired(u)?.map(|(x, y)| x * x * y).sum::<Real>() / u.sum(),
            Some(k) => {
                x.paired(u)?.map(|(x, y)| (x * k).cos() * y).sum::<Real>()
                    / if mode == Some(n / 2) && n.is_multiple_of(2) {
                        n as Real
                    } else {
                        n as Real / 2.
                    }
            }
        };
        d.point("signal", t, signal);
        if step.is_multiple_of((s.steps / 8).max(1)) {
            for (&a, &b) in x.iter().zip(u) {
                d.point(&format!("temperature step {step}"), a, b);
            }
        }
        Ok(())
    };
    observe(&mut d, 0, &initial)?;
    if s.method == Method::Forward {
        let mut run = start_diffusion(fields, ctx, s.ratio, initial)?;
        for step in 1..=s.steps {
            run.advance(1)?;
            let temperature = run.sample(Cell::from_components)?.temperature;
            observe(&mut d, step, &temperature)?;
            if step == s.steps && mode.is_some_and(|j| 2 * j == n) {
                check_alternating(s, &temperature, &mut d)?;
            }
        }
    } else {
        let mut plan = Transform::resolve(fields, grid.axis(), Normalization::Inverse)?;
        let factors = plan.modes().vector(factor);
        let coef = plan.forward(initial.map(|&t| Complex::new(t, 0.)))?;
        for step in 1..=s.steps {
            let signal = plan
                .modes()
                .vector(|i| coef[i] * factors[i].powf(step as Real));
            let temperature = plan.inverse(signal)?.map(|z| z.re);
            observe(&mut d, step, &temperature)?;
        }
    }
    let y = &d.curves["signal"];
    if let Some(j) = mode {
        let g = y[1].1 / y[0].1;
        let decay: Points = y
            .iter()
            .filter(|p| p.1.abs() > 1e-9)
            .map(|p| (p.0, p.1.abs().ln()))
            .collect();
        let rate = -statistics::linear_fit(&decay)?.slope;
        d.add("D", rate / lambda(j));
        d.add("q", TAU * j as Real / s.length);
        d.add("rate", rate);
        d.add("one_step", g);
        d.add("expected", factor(j));
        let multiplier_limit = (4. * n as Real * Real::EPSILON).clamp(1e-10, 0.001);
        d.add("multiplier_limit", multiplier_limit);
        require(
            (g - factor(j)).abs() < multiplier_limit,
            "incorrect heat multiplier",
        )?;
    } else {
        let diffusivity = statistics::linear_fit(y)?.slope / 2.;
        d.add("D", diffusivity);
    }
    d.add("ratio", s.ratio);
    d.add("mean_drift", drift);
    d.add("h", dt);
    d.add("dx", a);
    d.count("steps", s.steps);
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
