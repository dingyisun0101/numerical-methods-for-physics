//! Kepler motion in reduced coordinates, with mu = 1.
use crate::common::*;
use staged_physics::evolution::splitting::{drift, kick};
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    axis: f64,
    e: f64,
    step: f64,
    steps: usize,
    method: String,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            self.axis > 0.
                && (0.0..1.).contains(&self.e)
                && self.step > 0.
                && self.steps >= 100
                && matches!(self.method.as_str(), "verlet" | "symplectic"),
            "invalid orbit",
        )
    }
}
fn accel([x, y]: [f64; 2]) -> [f64; 2] {
    let a = -x.hypot(y).powi(-3);
    [a * x, a * y]
}
fn advance(x: &mut [[f64; 2]; 1], v: &mut [[f64; 2]; 1], h: f64, verlet: bool) -> Result<()> {
    kick(v, &[accel(x[0])], if verlet { h / 2. } else { h })?;
    drift(x, v, h)?;
    if verlet {
        kick(v, &[accel(x[0])], h / 2.)?;
    }
    Ok(())
}
/// Fit Ax² + 2Bxy + Cy² + 2Dx + 2Ey = 1 without a prescribed focus.
/// The origin is inside the orbit, so the constant term can be fixed.
fn conic(points: &Points) -> Result<[f64; 5]> {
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
        .sum::<f64>()
        / points.len() as f64)
        .sqrt();
    Ok([axis, ecc, angle, offset, rms])
}
pub fn solve(s: &Settings, _: u64, _: &ExecutionContext) -> Result<Data> {
    let r = s.axis * (1. - s.e);
    let speed = ((1. + s.e) / r).sqrt();
    let mut x = [[r, 0.]];
    let mut v = [[0., speed]];
    let mut d = Data::default();
    let mut passages = vec![];
    let mut angles = vec![];
    let (mut small, mut large) = (r, r);
    let (mut de, mut dl) = (0f64, 0f64);
    for n in 0..s.steps {
        let [a, b] = x[0];
        let old = a * v[0][0] + b * v[0][1];
        if n % (s.steps / 900).max(1) == 0 {
            d.point("orbit", a, b);
        }
        advance(&mut x, &mut v, s.step, s.method == "verlet")?;
        let [u, w] = x[0];
        let [vx, vy] = v[0];
        let len = u.hypot(w);
        small = small.min(len);
        large = large.max(len);
        let now = u * vx + w * vy;
        let time = (n + 1) as f64 * s.step;
        if old < 0. && now >= 0. && s.e > 0.001 {
            let f = -old / (now - old);
            passages.push((n as f64 + f) * s.step);
            angles.push((b + f * (w - b)).atan2(a + f * (u - a)));
        }
        let energy = (vx * vx + vy * vy) / 2. - 1. / len;
        de = de.max((energy + 0.5 / s.axis).abs());
        dl = dl.max((u * vy - w * vx - r * speed).abs());
        if n % (s.steps / 500).max(1) == 0 {
            d.point("area rate", time, (a * w - b * u) / (2. * s.step));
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
            .fold(0., f64::max),
    );
    d.add("turning_axis", (small + large) / 2.);
    d.add("energy_error", de);
    d.add("momentum_error", dl);
    d.add("h", s.step);
    d.add("verlet", f64::from(s.method == "verlet"));
    d.add("e", s.e);
    if s.e > 0.001 {
        require(passages.len() >= 2, "trajectory needs two periapses")?;
        let period = (passages.last().unwrap() - passages[0]) / (passages.len() - 1) as f64;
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
                .sum::<f64>()
                / (angles.len() - 1) as f64,
        );
    }
    for z in &mut v[0] {
        *z = -*z;
    }
    for _ in 0..s.steps {
        advance(&mut x, &mut v, s.step, s.method == "verlet")?;
    }
    d.add(
        "reversal_error",
        (x[0][0] - r)
            .hypot(x[0][1])
            .hypot(v[0][0])
            .hypot(v[0][1] + speed),
    );
    require(dl < 1e-9, "angular momentum loss")?;
    Ok(d)
}
pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let p = power(
        rows.iter()
            .filter(|r| r.values.contains_key("period") && r["verlet"] == 1.)
            .map(|r| (r["measured_axis"], r["period"])),
    );
    Ok((
        json!({"period_axis_exponent":p,"reference":1.5}),
        [
            trace(r, "orbit", "x", "y"),
            trace(r, "specific energy", "Time", "Specific energy"),
        ],
    ))
}
