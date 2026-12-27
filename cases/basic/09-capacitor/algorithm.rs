/// Prescribed boundary values and analytic references for the two test geometries.
fn reference(s: &Settings<Real>, x: usize, y: usize) -> Real {
    let n = s.n;
    if s.geometry == "smooth" {
        (PI * x as Real / n as Real).sin() * (PI * y as Real / n as Real).sinh() / PI.sinh()
    } else if s.geometry == "parallel" {
        y as Real / n as Real - 0.5
    } else {
        0.
    }
}

struct Grid {
    width: usize,
    phi: Vec<Real>,
    id: Vec<Option<usize>>,
    free: Vec<usize>,
    plates: Vec<i8>,
}

impl Grid {
    fn assemble(s: &Settings<Real>, h: Real) -> Self {
        let (n, w) = (s.n, s.n + 1);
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
                    phi[i] = reference(s, x, y);
                    if s.geometry == "parallel" && (y == 0 || y == n) {
                        plates[i] = if y == n { 1 } else { -1 };
                    }
                } else if s.geometry == "strips"
                    && x.abs_diff(n / 2) <= dx
                    && y.abs_diff(n / 2) == dy
                {
                    plates[i] = if y > n / 2 { 1 } else { -1 };
                    phi[i] = plates[i] as Real / 2.;
                } else {
                    id[i] = Some(free.len());
                    free.push(i);
                }
            }
        }

        Self {
            width: w,
            phi,
            id,
            free,
            plates,
        }
    }

    fn adjacent(&self, i: usize) -> [usize; 4] {
        let w = self.width;
        [i - 1, i + 1, i - w, i + w]
    }

    /// The right-hand side contains the prescribed neighbor potentials.
    fn rhs(&self) -> Vec<Real> {
        self.free
            .iter()
            .map(|&i| self.adjacent(i).iter().map(|&j| self.phi[j]).sum())
            .collect()
    }

    /// Matrix-free negative Laplacian restricted to unknown voltages.
    fn laplacian(&self, potential: &[Real], result: &mut [Real]) {
        for (k, &i) in self.free.iter().enumerate() {
            let neighbors = self
                .adjacent(i)
                .iter()
                .filter_map(|&j| self.id[j])
                .map(|j| potential[j])
                .sum::<Real>();
            result[k] = 4. * potential[k] - neighbors;
        }
    }

    fn charge(&self, x: usize, y: usize, parallel: bool) -> Real {
        let w = self.width;
        let n = w - 1;
        let i = y * w + x;
        if parallel {
            let inner = if y == n { i - w } else { i + w };
            let weight = if x == 0 || x == n { 0.5 } else { 1. };
            (self.phi[i] - self.phi[inner]) * weight
        } else {
            self.adjacent(i)
                .iter()
                .map(|&j| self.phi[i] - self.phi[j])
                .sum()
        }
    }
}

pub(crate) fn solve(s: &Settings<Real>, allow_roundoff: bool) -> Result<Data> {
    let (n, w) = (s.n, s.n + 1);
    let h = s.side / n as Real;
    let mut grid = Grid::assemble(s, h);
    let rhs = grid.rhs();
    let solution = conjugate_gradient(&rhs, s.tolerance, 1e-14, n * 12, |potential, result| {
        grid.laplacian(potential, result);
        Ok(())
    })?;
    // Report the actual CG test separately. At single precision the authored
    // residual target can lie below roundoff for the discrete Laplacian.
    // Its maximum absolute row sum is 8 for a full interior stencil.
    let scale =
        8. * solution.solution.iter().map(|v| v * v).sum::<Real>().sqrt() + solution.history[0];
    let scaled_residual = solution.residual / scale.max(Real::MIN_POSITIVE);
    require(
        solution.converged || (allow_roundoff && scaled_residual <= 8. * Real::EPSILON),
        "true CG residual exceeded the precision budget",
    )?;
    for (&i, &v) in grid.free.iter().zip(&solution.solution) {
        grid.phi[i] = v;
    }
    let (phi, plates) = (&grid.phi, &grid.plates);
    let mut d = Data::default();
    // Boundary and bulk edges can differ by many orders of magnitude.
    let mut energy = 0.;
    let mut compensation = 0.;
    let mut charges = [0.; 2];
    let mut error = Real::default();
    for (i, &residual) in solution.history.iter().enumerate() {
        d.point("residual", i as Real, residual);
    }
    for y in 0..=n {
        for x in 0..=n {
            let i = y * w + x;
            d.point(&format!("potential row {y}"), x as Real * h, phi[i]);
            if s.geometry != "strips" {
                error = error.max((phi[i] - reference(s, x, y)).abs());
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
                    let term = 0.5 * weight * (phi[i] - phi[j]).powi(2) - compensation;
                    let next = energy + term;
                    compensation = (next - energy) - term;
                    energy = next;
                }
            }
            if plates[i] != 0 {
                let q = grid.charge(x, y, s.geometry == "parallel");
                charges[usize::from(plates[i] > 0)] += q;
                if plates[i] > 0 {
                    d.point("upper charge", x as Real * h, q / h);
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
                d.point("axis potential", y as Real * h, phi[i]);
            }
        }
    }
    for (k, v) in [
        ("iterations", (solution.history.len() - 1) as Real),
        ("residual", solution.residual),
        ("threshold", solution.threshold),
        ("target_met", if solution.converged { 1. } else { 0. }),
        ("scaled_residual", scaled_residual),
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
        let charge_limit = (100. * s.tolerance.max(1e-11) * n as Real)
            .max(8. * Real::EPSILON * n as Real * charges[1].abs().max(1.));
        d.add("charge_limit", charge_limit);
        require(
            (2. * energy - charges[1]).abs() < charge_limit,
            &format!(
                "charge {} and energy {} disagree beyond {}",
                charges[1],
                2. * energy,
                charge_limit
            ),
        )?;
    }
    Ok(d)
}
