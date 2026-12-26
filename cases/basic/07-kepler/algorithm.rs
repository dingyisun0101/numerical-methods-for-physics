staged_math::compute::state! {
    struct Orbit { x: Real, y: Real, vx: Real, vy: Real }
}

fn acceleration([x, y]: [Real; 2]) -> [Real; 2] {
    let scale = -x.hypot(y).powi(-3);
    [scale * x, scale * y]
}

// Symplectic Euler uses a full kick. Verlet splits it around the drift.
fn advance(state: Orbit, step: Real, verlet: bool) -> Result<Orbit> {
    let mut position = [[state.x, state.y]];
    let mut velocity = [[state.vx, state.vy]];
    let first_kick = if verlet { step / 2. } else { step };
    kick(&mut velocity, &[acceleration(position[0])], first_kick)?;
    drift(&mut position, &velocity, step)?;
    if verlet {
        kick(&mut velocity, &[acceleration(position[0])], step / 2.)?;
    }
    let [[x, y]] = position;
    let [[vx, vy]] = velocity;
    Ok(Orbit { x, y, vx, vy })
}

/// Fit Ax² + 2Bxy + Cy² + 2Dx + 2Ey = 1 without a prescribed focus.
/// The origin is inside the orbit, so the constant term can be fixed.
fn conic(points: &Points) -> Result<[Real; 5]> {
    let mut m = [[0.; 6]; 5];
    for &(x, y) in points {
        let basis = [x * x, 2. * x * y, y * y, 2. * x, 2. * y, 1.];
        for i in 0..5 {
            for j in 0..6 {
                m[i][j] += basis[i] * basis[j];
            }
        }
    }
    for i in 0..5 {
        let pivot = (i..5)
            .max_by(|&a, &b| m[a][i].abs().total_cmp(&m[b][i].abs()))
            .unwrap();
        m.swap(i, pivot);
        let scale = m[i][i];
        require(scale.abs() > 1e-12, "singular conic")?;
        for v in &mut m[i] {
            *v /= scale;
        }
        let row = m[i];
        for (j, r) in m.iter_mut().enumerate() {
            if j != i {
                let w = r[i];
                for (v, z) in r.iter_mut().zip(row) {
                    *v -= w * z;
                }
            }
        }
    }
    let [a, b, c, d, e] = m.map(|row| row[5]);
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
    Ok([axis, ecc, angle, offset, rms])
}
pub(crate) fn solve(s: &Settings<Real>) -> Result<Data> {
    let r = s.axis * (1. - s.e);
    let speed = ((1. + s.e) / r).sqrt();
    let mut state = Orbit {
        x: r,
        y: 0.,
        vx: 0.,
        vy: speed,
    };
    let verlet = s.method == "verlet";
    let mut d = Data::default();
    let mut passages = vec![];
    let mut angles = vec![];
    let (mut small, mut large) = (r, r);
    let (mut de, mut dl) = (Real::default(), Real::default());
    for n in 0..s.steps {
        let previous = state;
        let old = previous.x * previous.vx + previous.y * previous.vy;
        if n % (s.steps / 900).max(1) == 0 {
            d.point("orbit", previous.x, previous.y);
        }
        state = advance(previous, s.step, verlet)?;
        let Orbit { x, y, vx, vy } = state;
        let len = x.hypot(y);
        small = small.min(len);
        large = large.max(len);
        let now = x * vx + y * vy;
        let time = (n + 1) as Real * s.step;
        if old < 0. && now >= 0. && s.e > 0.001 {
            let f = -old / (now - old);
            passages.push((n as Real + f) * s.step);
            angles
                .push((previous.y + f * (y - previous.y)).atan2(previous.x + f * (x - previous.x)));
        }
        let energy = (vx * vx + vy * vy) / 2. - 1. / len;
        de = de.max((energy + 0.5 / s.axis).abs());
        dl = dl.max((x * vy - y * vx - r * speed).abs());
        if n % (s.steps / 500).max(1) == 0 {
            d.point(
                "area rate",
                time,
                (previous.x * y - previous.y * x) / (2. * s.step),
            );
            d.point("specific energy", time, energy);
        }
    }
    let [axis, e, angle, offset, rms] = conic(&d.curves["orbit"])?;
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
    d.add("verlet", Real::from(s.method == "verlet"));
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
    state.vx = -state.vx;
    state.vy = -state.vy;
    for _ in 0..s.steps {
        state = advance(state, s.step, verlet)?;
    }
    d.add(
        "reversal_error",
        (state.x - r)
            .hypot(state.y)
            .hypot(state.vx)
            .hypot(state.vy + speed),
    );
    let angular_limit =
        (64. * Real::EPSILON * (s.steps as Real).sqrt() * (r * speed).abs().max(1.)).max(1e-9);
    d.add("angular_limit", angular_limit);
    require(dl < angular_limit, "angular momentum loss")?;
    Ok(d)
}
