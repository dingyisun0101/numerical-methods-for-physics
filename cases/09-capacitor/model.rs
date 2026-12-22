//! Five-point Dirichlet systems. Unit permittivity and unit voltage difference.
use crate::common::*;
use staged_math::algorithm::iterative::conjugate_gradient;
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    n: usize,
    side: f64,
    gap: f64,
    width: f64,
    tolerance: f64,
    geometry: String,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        let aligned = |v: f64| {
            let i = v * self.n as f64 / (2. * self.side);
            (i - i.round()).abs() < 1e-9
        };
        require(
            self.n.is_multiple_of(2)
                && (8..=512).contains(&self.n)
                && self.side > 0.
                && self.tolerance > 0.
                && self.gap > 0.
                && self.width > 0.
                && matches!(self.geometry.as_str(), "strips" | "parallel" | "smooth")
                && (self.geometry != "strips"
                    || (self.gap < self.side
                        && self.width < self.side
                        && aligned(self.gap)
                        && aligned(self.width))),
            "grid must resolve the plate coordinates",
        )
    }
}
pub fn solve(s: &Settings, _: u64, _: &ExecutionContext) -> Result<Data> {
    let (n, w) = (s.n, s.n + 1);
    let h = s.side / n as f64;
    let exact = |x: usize, y: usize| {
        if s.geometry == "smooth" {
            (PI * x as f64 / n as f64).sin() * (PI * y as f64 / n as f64).sinh() / PI.sinh()
        } else if s.geometry == "parallel" {
            y as f64 / n as f64 - 0.5
        } else {
            0.
        }
    };
    let mut phi = vec![0.; w * w];
    let mut id = vec![None; w * w];
    let mut free = vec![];
    let mut plates = vec![0i8; w * w];
    let dy = (s.gap / (2. * h)).round() as usize;
    let dx = (s.width / (2. * h)).round() as usize;
    for y in 0..=n {
        for x in 0..=n {
            let i = y * w + x;
            if x == 0 || x == n || y == 0 || y == n {
                phi[i] = exact(x, y);
                if s.geometry == "parallel" && (y == 0 || y == n) {
                    plates[i] = if y == n { 1 } else { -1 };
                }
            } else if s.geometry == "strips" && x.abs_diff(n / 2) <= dx && y.abs_diff(n / 2) == dy {
                plates[i] = if y > n / 2 { 1 } else { -1 };
                phi[i] = plates[i] as f64 / 2.;
            } else {
                id[i] = Some(free.len());
                free.push(i);
            }
        }
    }
    let adjacent = |i: usize| [i - 1, i + 1, i - w, i + w];
    let rhs: Vec<_> = free
        .iter()
        .map(|&i| adjacent(i).iter().map(|&j| phi[j]).sum::<f64>())
        .collect();
    let solution = conjugate_gradient(&rhs, s.tolerance, 1e-14, n * 12, |v, b| {
        for (k, &i) in free.iter().enumerate() {
            b[k] = 4. * v[k]
                - adjacent(i)
                    .iter()
                    .filter_map(|&j| id[j])
                    .map(|j| v[j])
                    .sum::<f64>();
        }
        Ok(())
    })?;
    require(
        solution.converged,
        "true CG residual exceeded the threshold",
    )?;
    for (&i, &v) in free.iter().zip(&solution.solution) {
        phi[i] = v;
    }
    let mut d = Data::default();
    let mut energy = 0.;
    let mut charges = [0.; 2];
    let mut error = 0f64;
    for (i, &residual) in solution.history.iter().enumerate() {
        d.point("residual", i as f64, residual);
    }
    for y in 0..=n {
        for x in 0..=n {
            let i = y * w + x;
            let mut q = 0.;
            d.point(&format!("potential row {y}"), x as f64 * h, phi[i]);
            if s.geometry != "strips" {
                error = error.max((phi[i] - exact(x, y)).abs());
            }
            for (j, weight) in [
                (
                    x.checked_sub(1).map(|_| i - 1),
                    if y == 0 || y == n { 0.5 } else { 1. },
                ),
                (
                    y.checked_sub(1).map(|_| i - w),
                    if x == 0 || x == n { 0.5 } else { 1. },
                ),
            ] {
                if let Some(j) = j {
                    energy += 0.5 * weight * (phi[i] - phi[j]).powi(2);
                }
            }
            if plates[i] != 0 {
                if s.geometry == "parallel" {
                    q = (phi[i] - phi[if y == n { i - w } else { i + w }])
                        * if x == 0 || x == n { 0.5 } else { 1. };
                } else {
                    for j in adjacent(i) {
                        q += phi[i] - phi[j];
                    }
                }
                charges[usize::from(plates[i] > 0)] += q;
                if plates[i] > 0 {
                    d.point("upper charge", x as f64 * h, q / h);
                }
            }
            if x > 0 && x < n && y > 0 && y < n {
                d.point(
                    &format!("field row {y}"),
                    (phi[i - 1] - phi[i + 1]) / (2. * h),
                    (phi[i - w] - phi[i + w]) / (2. * h),
                );
            }
            if x == n / 2 {
                d.point("axis potential", y as f64 * h, phi[i]);
            }
        }
    }
    for (k, v) in [
        ("iterations", (solution.history.len() - 1) as f64),
        ("residual", solution.residual),
        ("threshold", solution.threshold),
        ("dx", h),
        ("gap", s.gap),
        ("side", s.side),
        ("reference_error", error),
    ] {
        d.add(k, v);
    }
    if s.geometry != "smooth" {
        let ideal = if s.geometry == "parallel" {
            1.
        } else {
            s.width / s.gap
        };
        d.add("C_charge", charges[1]);
        d.add("C_energy", 2. * energy);
        d.add("net_charge", charges[0] + charges[1]);
        d.add("fringe_excess", charges[1] / ideal - 1.);
        require(
            (2. * energy - charges[1]).abs() < 100. * s.tolerance.max(1e-11) * n as f64,
            "charge and energy disagree",
        )?;
    }
    Ok(d)
}
pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let slope = if r.values.contains_key("C_charge") {
        power(rows.iter().map(|r| (r["gap"], r["C_charge"])))
    } else {
        power(rows.iter().map(|r| (r["dx"], r["reference_error"])))
    };
    Ok((
        json!({"log_slope":slope,"preconditioner":"none"}),
        [
            trace(r, "axis potential", "Height", "Potential"),
            trace(r, "residual", "CG iteration", "Residual norm"),
        ],
    ))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn uniform_capacitance() -> Result<()> {
        let p = Settings {
            n: 16,
            side: 1.,
            gap: 1.,
            width: 1.,
            tolerance: 1e-11,
            geometry: "parallel".into(),
        };
        let d = solve(&p, 0, &ExecutionContext::cpu()?)?;
        assert!((d["C_charge"] - 1.).abs() < 1e-9 && d["reference_error"] < 1e-9);
        Ok(())
    }
}
