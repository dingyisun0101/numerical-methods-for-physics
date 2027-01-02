use wishbone::{prelude::NEW_OBJ, types::ResultIn};

struct Orbit {
    position: [Real; 2],
    velocity: [Real; 2],
}

fn dot(a: [Real; 2], b: [Real; 2]) -> Real {
    a[0] * b[0] + a[1] * b[1]
}
fn wedge(a: [Real; 2], b: [Real; 2]) -> Real {
    a[0] * b[1] - a[1] * b[0]
}

fn kick(state: &mut Orbit, duration: Real) -> Result<()> {
    let [x, y] = state.position;
    let scale = -x.hypot(y).powi(-3);
    require(scale.is_finite(), "singular Kepler force")?;
    for i in 0..2 {
        state.velocity[i] += duration * (scale * state.position[i]);
    }
    Ok(())
}
fn advance(state: &mut Orbit, step: Real, method: Method) -> Result<()> {
    let first = if method == Method::Verlet {
        step / 2.
    } else {
        step
    };
    kick(state, first)?;
    for i in 0..2 {
        state.position[i] += step * state.velocity[i];
    }
    if method == Method::Verlet {
        kick(state, step / 2.)?;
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
    let mut gram = [[0.; 5]; 5];
    let mut rhs = [0.; 5];
    for &(x, y) in points {
        let basis = [x * x, 2. * x * y, y * y, 2. * x, 2. * y];
        for i in 0..5 {
            rhs[i] += basis[i];
            for j in 0..5 {
                gram[i][j] += basis[i] * basis[j];
            }
        }
    }
    let system = square(5, |i, j| gram[i][j])?;
    let coefficients = samples::<Real>(
        (&vector(&rhs)?)
            .result_in(NEW_OBJ)
            .linear_system_solution(&system, (1e-12 as Real).scalar())?
            .finish(),
    );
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
pub(crate) fn solve(s: &Settings<Real>, gpu: bool) -> Result<Data> {
    let r = s.axis * (1. - s.e);
    require(
        r > 0. && r.is_finite(),
        "unresolved periapsis distance at this precision",
    )?;
    let speed = ((1. + s.e) / r).sqrt();
    let mut state = Orbit {
        position: [r, 0.],
        velocity: [0., speed],
    };
    let mut d = Data::default();
    let mut passages = Samples::new();
    let mut angles = Samples::new();
    let (mut small, mut large) = (r, r);
    let (mut de, mut dl) = (Real::default(), Real::default());
    let mut velocities = Vec::with_capacity(2 * OBSERVATION_BATCH);
    let mut radii = Vec::with_capacity(OBSERVATION_BATCH);
    for n in 0..s.steps {
        let previous = state.position;
        let old = dot(previous, state.velocity);
        if n % (s.steps / 900).max(1) == 0 {
            d.point("orbit", previous[0], previous[1]);
        }
        advance(&mut state, s.step, s.method)?;
        let (x, y) = (state.position[0], state.position[1]);
        let len = x.hypot(y);
        small = small.min(len);
        large = large.max(len);
        let now = dot(state.position, state.velocity);
        let time = (n + 1) as Real * s.step;
        if old < 0. && now >= 0. && s.e > 0.001 {
            let f = -old / (now - old);
            passages.push((n as Real + f) * s.step);
            angles.push(
                (previous[1] + f * (y - previous[1])).atan2(previous[0] + f * (x - previous[0])),
            );
        }
        // The force remains sequential. Kinetic terms for completed steps are independent.
        velocities.extend(state.velocity);
        radii.push(len);
        if radii.len() == OBSERVATION_BATCH || n + 1 == s.steps {
            let start = n + 1 - radii.len();
            for (j, (v, r)) in squares(&velocities, gpu)?
                .as_chunks::<2>()
                .0
                .iter()
                .zip(&radii)
                .enumerate()
            {
                let energy = (v[0] + v[1]) / 2. - 1. / r;
                de = de.max((energy + 0.5 / s.axis).abs());
                if (start + j).is_multiple_of((s.steps / 500).max(1)) {
                    d.point("specific energy", (start + j + 1) as Real * s.step, energy);
                }
            }
            velocities.clear();
            radii.clear();
        }
        dl = dl.max((wedge(state.position, state.velocity) - r * speed).abs());
        if n % (s.steps / 500).max(1) == 0 {
            d.point(
                "area rate",
                time,
                wedge(previous, state.position) / (2. * s.step),
            );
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
    state.velocity = state.velocity.map(|v| -v);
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
