fn acceleration(position: &Vector<Real>) -> Vector<Real> {
    let scale = -position.norm().powi(-3);
    position.map(|x| scale * x)
}

fn advance(state: &mut Motion<Real>, step: Real, method: Method) -> Result<()> {
    let first = match method {
        Method::Verlet => step / 2.,
        Method::Symplectic => step,
    };
    state.kick(acceleration(&state.position), TimeStep(first))?;
    state.drift(TimeStep(step))?;
    if method == Method::Verlet {
        state.kick(acceleration(&state.position), TimeStep(step / 2.))?;
    }
    Ok(())
}

struct Ellipse {
    axis: Real,
    ecc: Real,
    angle: Real,
    offset: Real,
    rms: Real,
}

/// Fit Ax² + 2Bxy + Cy² + 2Dx + 2Ey = 1 without a prescribed focus.
/// The origin is inside the orbit, so the constant term can be fixed.
fn conic(points: &Points) -> Result<Ellipse> {
    let terms = Axis::named("quadratic coefficient", 5)?;
    let mut gram = terms.matrix(&terms, |_, _| 0.)?;
    let mut rhs = terms.vector(|_| 0.);
    for &(x, y) in points {
        let basis = terms.vector(|i| match i {
            0 => x * x,
            1 => 2. * x * y,
            2 => y * y,
            3 => 2. * x,
            _ => 2. * y,
        });
        for i in terms.indices() {
            rhs[i] += basis[i];
            for j in terms.indices() {
                gram[(i, j)] += basis[i] * basis[j];
            }
        }
    }
    let coefficients = gram.solve(&rhs, 1e-12)?;
    let (a, b, c, d, e) = (
        coefficients[0],
        coefficients[1],
        coefficients[2],
        coefficients[3],
        coefficients[4],
    );
    let det = a * c - b * b;
    require(a > 0. && det > 0., "orbit is not elliptic")?;
    let (cx, cy) = ((b * e - c * d) / det, (b * d - a * e) / det);
    let angle = 0.5 * (-2. * b).atan2(c - a);
    let spread = (a - c).hypot(2. * b);
    let axis = (2. * (1. - d * cx - e * cy) / (a + c - spread)).sqrt();
    let ecc = (2. * spread / (a + c + spread)).sqrt();
    let (dx, dy) = (axis * ecc * angle.cos(), axis * ecc * angle.sin());
    let offset = (cx + dx).hypot(cy + dy).min((cx - dx).hypot(cy - dy));
    let rms = (points
        .iter()
        .map(|&(x, y)| {
            (a * x * x + 2. * b * x * y + c * y * y + 2. * d * x + 2. * e * y - 1.).powi(2)
        })
        .sum::<Real>()
        / points.len() as Real)
        .sqrt();
    Ok(Ellipse {
        axis,
        ecc,
        angle,
        offset,
        rms,
    })
}
pub(crate) fn solve(s: &Settings<Real>) -> Result<Data> {
    let r = Positive::new(s.axis * (1. - s.e))
        .map_err(|_| "unresolved periapsis distance at this precision")?
        .value();
    let speed = ((1. + s.e) / r).sqrt();
    let plane = Axis::named("orbital plane", 2)?;
    let mut state = Motion {
        position: plane.vector(|i| if i == 0 { r } else { 0. }),
        velocity: plane.vector(|i| if i == 1 { speed } else { 0. }),
    };
    let mut d = Data::default();
    let mut passages = Samples::new();
    let mut angles = Samples::new();
    let (mut small, mut large) = (r, r);
    let (mut de, mut dl) = (Real::default(), Real::default());
    for n in 0..s.steps {
        let previous = state.position.clone();
        let old = previous.dot(&state.velocity)?;
        if n % (s.steps / 900).max(1) == 0 {
            d.point("orbit", previous[0], previous[1]);
        }
        advance(&mut state, s.step, s.method)?;
        let (x, y) = (state.position[0], state.position[1]);
        let len = state.position.norm();
        small = small.min(len);
        large = large.max(len);
        let now = state.position.dot(&state.velocity)?;
        let time = (n + 1) as Real * s.step;
        if old < 0. && now >= 0. && s.e > 0.001 {
            let f = -old / (now - old);
            passages.push((n as Real + f) * s.step);
            angles.push(
                (previous[1] + f * (y - previous[1])).atan2(previous[0] + f * (x - previous[0])),
            );
        }
        let energy = state.velocity.norm_squared() / 2. - 1. / len;
        de = de.max((energy + 0.5 / s.axis).abs());
        dl = dl.max((state.position.wedge(&state.velocity)? - r * speed).abs());
        if n % (s.steps / 500).max(1) == 0 {
            d.point(
                "area rate",
                time,
                previous.wedge(&state.position)? / (2. * s.step),
            );
            d.point("specific energy", time, energy);
        }
    }
    let Ellipse {
        axis,
        ecc: e,
        angle,
        offset,
        rms,
    } = conic(&d.curves["orbit"])?;
    d.add("measured_axis", axis);
    d.add("measured_e", e);
    if s.e > 0.001 {
        d.add("orientation", angle);
    }
    d.add("focus_offset", offset);
    d.add("ellipse_rms", rms);
    d.add(
        "area_rate_error",
        d.curves["area rate"]
            .iter()
            .map(|(_, rate)| (rate - 0.5 * r * speed).abs())
            .fold(0., Real::max),
    );
    d.add("turning_axis", (small + large) / 2.);
    d.add("energy_error", de);
    d.add("momentum_error", dl);
    d.add("h", s.step);
    d.flag("verlet", s.method == Method::Verlet);
    d.add("axis", s.axis);
    d.add("e", s.e);
    if s.e > 0.001 {
        require(passages.len() >= 2, "trajectory needs two periapses")?;
        let period = (passages.last().unwrap() - passages[0]) / (passages.len() - 1) as Real;
        d.add("period", period);
        d.add("mu", TAU.powi(2) * axis.powi(3) / period.powi(2));
        d.add(
            "precession",
            angles
                .windows(2)
                .map(|w| {
                    let a = w[1] - w[0];
                    a.sin().atan2(a.cos())
                })
                .sum::<Real>()
                / (angles.len() - 1) as Real,
        );
    }
    state.velocity = state.velocity.map(|&v| -v);
    for _ in 0..s.steps {
        advance(&mut state, s.step, s.method)?;
    }
    d.add(
        "reversal_error",
        (state.position[0] - r)
            .hypot(state.position[1])
            .hypot(state.velocity[0])
            .hypot(state.velocity[1] + speed),
    );
    let angular_limit =
        (64. * Real::EPSILON * (s.steps as Real).sqrt() * (r * speed).abs().max(1.)).max(1e-9);
    d.add("angular_limit", angular_limit);
    require(dl < angular_limit, "angular momentum loss")?;
    Ok(d)
}
