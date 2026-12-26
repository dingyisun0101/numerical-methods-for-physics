/// The alternating mode is an eigenvector of the periodic forward stencil.
/// Propagate its known multiplier on a scalar field independently of the stencil.
fn alternating_field(fields: Fields, s: &Settings<Real>, ctx: &dyn Executor) -> Result<Vec<Real>> {
    let mut field = fields.real([s.n])?;
    let mut inputs = Inputs::new();
    inputs.bind(
        &field,
        (0..s.n)
            .map(|i| {
                if (i + s.mode).is_multiple_of(2) {
                    1.0
                } else {
                    -1.0
                }
            })
            .collect::<Vec<_>>(),
    )?;
    let multiplier = 1. - 4. * s.ratio;
    let scale = staged_math::stencil::pointwise(&mut field, move |x| multiplier * *x)?;
    let mut run = ctx.start(&fields.program().transition(scale), &inputs)?;
    run.advance(s.steps as u64)?;
    Ok(run.state().observe(&field)?.to_vec())
}

pub(crate) fn solve(
    fields: Fields,
    s: &Settings<Real>,
    _: u64,
    ctx: &dyn Executor,
) -> Result<Data> {
    let n = s.n;
    let a = s.length / n as Real;
    let dt = s.ratio * a * a;
    let q = TAU * s.mode as Real / s.length;
    let lambda = |j: usize| 4. * (PI * j as Real / n as Real).sin().powi(2) / a.powi(2);
    let factor = |j: usize| {
        let z = dt * lambda(j);
        match s.method.as_str() {
            "forward" => 1. - z,
            "midpoint" => (1. - z / 2.) / (1. + z / 2.),
            _ => (-z).exp(),
        }
    };
    let factors: Vec<_> = (0..n).map(factor).collect();
    let x: Vec<_> = (0..n).map(|i| a * i as Real - s.length / 2.).collect();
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
    let coef = transform(
        fields,
        u.iter().map(|&t| Complex::new(t, 0.)).collect(),
        false,
    )?;
    let mut plan = FourierPlan::resolve(fields, n, Normalization::Inverse)?;
    let mut d = Data::default();
    let mut drift = Real::default();
    for step in 0..=s.steps {
        if step > 0 {
            if s.method == "forward" {
                u = (0..n)
                    .map(|i| u[i] + s.ratio * (u[(i + n - 1) % n] + u[(i + 1) % n] - 2. * u[i]))
                    .collect();
            } else {
                // A fixed diagonal factorization applied to every mode.
                let mut signal: Vec<_> = coef
                    .iter()
                    .enumerate()
                    .map(|(j, z)| *z * factors[j].powf(step as Real))
                    .collect();
                plan.inverse(&mut signal)?;
                u = signal.iter().map(|z| z.re).collect();
            }
        }
        let t = dt * step as Real;
        drift = drift.max((mean(&u) - start).abs());
        let signal = if s.mode == 0 {
            x.iter().zip(&u).map(|(x, y)| x * x * y).sum::<Real>() / u.iter().sum::<Real>()
        } else {
            x.iter()
                .zip(&u)
                .map(|(x, y)| (x * q).cos() * y)
                .sum::<Real>()
                / if s.mode * 2 == n {
                    n as Real
                } else {
                    n as Real / 2.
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
        let reference = alternating_field(fields, s, ctx)?;
        let mut error = Real::default();
        let field_limit = (8. * s.steps as Real * Real::EPSILON).clamp(1e-10, 0.01);
        d.add("field_limit", field_limit);
        for (actual, expected) in u.iter().zip(reference) {
            let difference = (actual - expected).abs();
            require(
                difference < field_limit * (1. + expected.abs()),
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
