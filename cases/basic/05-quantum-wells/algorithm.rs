/// Inverse iteration suppresses high-frequency errors in the four low modes.
/// The positive Dirichlet matrix admits a tridiagonal factorization without
/// pivoting. Evaluate the Rayleigh quotient as a sum of bond energies.
fn refine_low_modes(modes: &mut [(Real, Vec<Real>)], potential: &[Real], coupling: Real) {
    let n = potential.len();
    let mut inv = vec![0.; n];
    for i in 0..n {
        let previous = if i == 0 { 0. } else { coupling * inv[i - 1] };
        inv[i] = (potential[i] + coupling * (2. - previous)).recip();
    }
    for j in 0..4 {
        let (earlier, rest) = modes.split_at_mut(j);
        let (energy, v) = &mut rest[0];
        for _ in 0..2 {
            for i in 0..n {
                let previous = if i == 0 { 0. } else { v[i - 1] };
                v[i] = (v[i] + coupling * previous) * inv[i];
            }
            for i in (0..n - 1).rev() {
                v[i] += coupling * inv[i] * v[i + 1];
            }
            for (_, basis) in earlier.iter() {
                let projection = v.iter().zip(basis).map(|(x, b)| x * b).sum::<Real>();
                for (x, b) in v.iter_mut().zip(basis) {
                    *x -= projection * b;
                }
            }
            let norm = v.iter().map(|x| x * x).sum::<Real>().sqrt();
            for x in v.iter_mut() {
                *x /= norm;
            }
        }
        let bonds = v[0].powi(2)
            + v[n - 1].powi(2)
            + v.windows(2).map(|b| (b[0] - b[1]).powi(2)).sum::<Real>();
        *energy = coupling * bonds
            + v.iter()
                .zip(potential)
                .map(|(x, p)| p * x * x)
                .sum::<Real>();
    }
}

// Factor (I + i dt H / 2) once and reuse it at every midpoint step.
struct Midpoint<'a> {
    potential: &'a [Real],
    hopping: Real,
    z: Complex,
    coupling: Complex,
    inverse_pivot: Vec<Complex>,
    rhs: Vec<Complex>,
}

impl<'a> Midpoint<'a> {
    fn factor(potential: &'a [Real], diagonal: &[Real], hopping: Real, step: Real) -> Self {
        let z = Complex::new(0., step / 2.);
        let coupling = z * hopping;
        let mut inverse_pivot = vec![Complex::default(); diagonal.len()];
        for (i, &entry) in diagonal.iter().enumerate() {
            let correction = if i == 0 {
                Complex::default()
            } else {
                coupling * coupling * inverse_pivot[i - 1]
            };
            inverse_pivot[i] = (1. + z * entry - correction).inv();
        }
        Self {
            potential,
            hopping,
            z,
            coupling,
            inverse_pivot,
            rhs: vec![Complex::default(); diagonal.len()],
        }
    }

    fn advance(&mut self, psi: &mut [Complex]) {
        // Solve for the increment (I + z H) delta = -2 z H psi.
        // First differences avoid cancellation after scaling by 1/a².
        let mut left = Complex::default();
        for i in 0..psi.len() {
            let right = psi.get(i + 1).copied().unwrap_or_default();
            let laplacian = (left - psi[i]) + (right - psi[i]);
            let h_psi = laplacian * self.hopping + psi[i] * self.potential[i];
            let change = -2. * self.z * h_psi;
            let correction = if i == 0 {
                Complex::default()
            } else {
                self.coupling * self.rhs[i - 1]
            };
            self.rhs[i] = (change - correction) * self.inverse_pivot[i];
            left = psi[i];
        }
        let mut delta = Complex::default();
        for i in (0..psi.len()).rev() {
            delta = self.rhs[i] - self.inverse_pivot[i] * self.coupling * delta;
            psi[i] += delta;
        }
    }
}

pub(crate) fn solve(s: &Settings<Real>) -> Result<Data> {
    let n = s.n;
    let a = s.length / (n + 1) as Real;
    let x: Vec<_> = (1..=n).map(|i| a * i as Real - s.length / 2.).collect();
    let off = -0.5 / a.powi(2);
    let potential: Vec<_> = x
        .iter()
        .map(|q| if q.abs() < s.width / 2. { s.height } else { 0. })
        .collect();
    let diag: Vec<_> = potential.iter().map(|v| -2. * off + v).collect();
    let mut matrix = vec![0.; n * n];
    for i in 0..n {
        matrix[i * n + i] = diag[i];
        if i > 0 {
            matrix[i * n + i - 1] = off;
            matrix[(i - 1) * n + i] = off;
        }
    }
    let mut eigen = spectrum(&matrix, n)?;
    // Compare the roundoff scale of a matrix entry with the box spectrum check.
    if Real::EPSILON / a.powi(2) > 1e-8 {
        refine_low_modes(&mut eigen, &potential, -off);
    }
    let mut d = Data::default();
    let mut worst = Real::default();
    for (j, (e, v)) in eigen.iter().enumerate() {
        let mode = (j + 1) as Real;
        d.point("energy ladder", mode, *e);
        if s.height == 0. {
            let reference = 2. * (mode * PI / (2. * (n + 1) as Real)).sin().powi(2) / a.powi(2);
            require(
                (e - reference).abs()
                    < (1e-8 * reference.max(1.)).max(32. * Real::EPSILON / a.powi(2)),
                "box spectrum mismatch",
            )?;
        }
        if j < 4 {
            let parity: Real = v.iter().zip(v.iter().rev()).map(|(u, w)| u * w).sum();
            d.add(&format!("parity_{j}"), parity);
            for i in 0..n {
                let neighbors =
                    if i == 0 { 0. } else { v[i - 1] } + v.get(i + 1).copied().unwrap_or(0.);
                worst = worst.max(((diag[i] - e) * v[i] + off * neighbors).abs());
                d.point(&format!("eigenfunction {j}"), x[i], v[i] / a.sqrt());
            }
        }
    }
    let gap = eigen[1].0 - eigen[0].0;
    require(
        gap > 100. * worst && d["parity_0"] > 0.99 && d["parity_1"] < -0.99,
        "unresolved even/odd pair",
    )?;
    d.add("length", s.length);
    d.add("a", a);
    d.add("height", s.height);
    d.add("width", s.width);
    d.add("gap", gap);
    d.add("energy_1", eigen[0].0);
    if s.height == 0. {
        d.add(
            "grid_error",
            (eigen[0].0 - PI.powi(2) / (2. * s.length.powi(2))).abs(),
        );
    }
    d.add("residual", worst);
    d.add("predicted_period", TAU / gap);
    let sign = (0..n / 2)
        .map(|i| eigen[0].1[i] * eigen[1].1[i])
        .sum::<Real>()
        .signum();
    // sqrt(a)-weighted amplitudes have unit Euclidean norm.
    let mut psi: Vec<_> = (0..n)
        .map(|i| {
            Complex::new(
                (eigen[0].1[i] + sign * eigen[1].1[i]) / (2 as Real).sqrt(),
                0.,
            )
        })
        .collect();
    let mut midpoint = Midpoint::factor(&potential, &diag, off, s.step);
    let mut err = Real::default();
    for t in 0..=s.steps {
        if t > 0 {
            midpoint.advance(&mut psi);
        }
        if t % 4 == 0 {
            let left = psi[..n / 2].iter().map(|z| z.norm_sqr()).sum::<Real>()
                + if n % 2 == 1 {
                    psi[n / 2].norm_sqr() / 2.
                } else {
                    0.
                };
            d.point("left probability", t as Real * s.step, left);
            err = err.max((psi.iter().map(|z| z.norm_sqr()).sum::<Real>() - 1.).abs());
        }
    }
    d.add("norm_error", err);
    let norm_limit = (8. * s.steps as Real * Real::EPSILON).clamp(1e-8, 0.01);
    d.add("norm_limit", norm_limit);
    require(err < norm_limit, "midpoint norm loss")?;
    d.add(
        "measured_period",
        period(&d.curves["left probability"], 0.5)?,
    );
    Ok(d)
}
