/// Prescribed boundary values and analytic references for the two test geometries.
fn reference(s: &Settings<Real>, x: usize, y: usize) -> Real {
    let n = s.n;
    if s.geometry == Geometry::Smooth {
        (PI * x as Real / n as Real).sin() * (PI * y as Real / n as Real).sinh() / PI.sinh()
    } else if s.geometry == Geometry::Parallel {
        y as Real / n as Real - 0.5
    } else {
        0.
    }
}

type Node = (usize, usize);
#[derive(Clone, Copy, PartialEq)]
enum Plate {
    Upper,
    Lower,
}
struct Grid {
    phi: Matrix<Real>,
    id: Matrix<Option<usize>>,
    free: Vector<Node>,
    plates: Matrix<Option<Plate>>,
}
impl Grid {
    fn assemble(s: &Settings<Real>, h: Real) -> Result<Self> {
        let n = s.n;
        let vertical = Axis::named("height", n + 1)?;
        let horizontal = Axis::named("horizontal position", n + 1)?;
        let mut phi = vertical.matrix(&horizontal, |_, _| 0.)?;
        let mut id = phi.map(|_| None);
        let mut free = Samples::new();
        let mut plates = phi.map(|_| None);
        let dy = (s.gap / (2. * h)).round() as usize;
        let dx = (s.width / (2. * h)).round() as usize;
        for y in 0..=n {
            for x in 0..=n {
                let i = (y, x);
                if x == 0 || x == n || y == 0 || y == n {
                    phi[i] = reference(s, x, y);
                    if s.geometry == Geometry::Parallel && (y == 0 || y == n) {
                        plates[i] = Some(if y == n { Plate::Upper } else { Plate::Lower });
                    }
                } else if s.geometry == Geometry::Strips
                    && x.abs_diff(n / 2) <= dx
                    && y.abs_diff(n / 2) == dy
                {
                    plates[i] = Some(if y > n / 2 {
                        Plate::Upper
                    } else {
                        Plate::Lower
                    });
                    phi[i] = if y > n / 2 { 0.5 } else { -0.5 };
                } else {
                    id[i] = Some(free.len());
                    free.push(i);
                }
            }
        }

        let unknown = Axis::named("unknown potential", free.len())?;
        Ok(Self {
            phi,
            id,
            free: Vector::from_values(&unknown, free)?,
            plates,
        })
    }
    fn adjacent((y, x): Node) -> impl Iterator<Item = Node> {
        [(y, x - 1), (y, x + 1), (y - 1, x), (y + 1, x)].into_iter()
    }
    fn rhs(&self) -> Vector<Real> {
        self.free
            .map(|&i| Self::adjacent(i).map(|j| self.phi[j]).sum())
    }
    fn laplacian(&self, k: usize, potential: &Vector<Real>) -> Real {
        let neighbors = Self::adjacent(self.free[k])
            .filter_map(|j| self.id[j])
            .map(|j| potential[j])
            .sum::<Real>();
        4. * potential[k] - neighbors
    }

    fn charge(&self, x: usize, y: usize, parallel: bool) -> Real {
        let n = self.phi.rows().length() - 1;
        let i = (y, x);
        if parallel {
            let inner = if y == n { (y - 1, x) } else { (y + 1, x) };
            let weight = if x == 0 || x == n { 0.5 } else { 1. };
            (self.phi[i] - self.phi[inner]) * weight
        } else {
            Self::adjacent(i).map(|j| self.phi[i] - self.phi[j]).sum()
        }
    }
}

pub(crate) fn solve(s: &Settings<Real>, allow_roundoff: bool) -> Result<Data> {
    let n = s.n;
    let h = s.side / n as Real;
    let mut grid = Grid::assemble(s, h)?;
    let rhs = grid.rhs();
    let operator = LinearOperator::on(rhs.axis(), |k, v: &Vector<Real>| grid.laplacian(k, v));
    let solution = operator.conjugate_gradient(&rhs, s.tolerance, 1e-14, n * 12)?;
    // Report the actual CG test separately. At single precision the authored
    // residual target can lie below roundoff for the discrete Laplacian.
    // Its maximum absolute row sum is 8 for a full interior stencil.
    let scale = 8. * solution.solution.norm_squared().sqrt() + solution.history[0];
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
    let (mut lower, mut upper) = (0., 0.);
    let mut error = Real::default();
    for (i, &residual) in solution.history.iter().enumerate() {
        d.point("residual", i as Real, residual);
    }
    for y in 0..=n {
        for x in 0..=n {
            let i = (y, x);
            d.point(&format!("potential row {y}"), x as Real * h, phi[i]);
            if s.geometry != Geometry::Strips {
                error = error.max((phi[i] - reference(s, x, y)).abs());
            }
            for (j, weight) in [
                (
                    x.checked_sub(1).map(|j| (y, j)),
                    if y == 0 || y == n { 0.5 } else { 1. },
                ),
                (
                    y.checked_sub(1).map(|j| (j, x)),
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
            if let Some(plate) = plates[i] {
                let q = grid.charge(x, y, s.geometry == Geometry::Parallel);
                if plate == Plate::Lower {
                    lower += q;
                } else {
                    upper += q;
                    d.point("upper charge", x as Real * h, q / h);
                }
            }
            if x > 0 && x < n && y > 0 && y < n {
                d.point(
                    &format!("field row {y}"),
                    (phi[(y, x - 1)] - phi[(y, x + 1)]) / (2. * h),
                    (phi[(y - 1, x)] - phi[(y + 1, x)]) / (2. * h),
                );
            }
            if x == n / 2 {
                d.point("axis potential", y as Real * h, phi[i]);
            }
        }
    }
    for (k, v) in [
        ("residual", solution.residual),
        ("threshold", solution.threshold),
        ("scaled_residual", scaled_residual),
        ("dx", h),
        ("gap", s.gap),
        ("side", s.side),
    ] {
        d.add(k, v);
    }
    d.flag("target_met", solution.converged);
    d.count("iterations", solution.history.len() - 1);
    if s.geometry != Geometry::Strips {
        d.add("reference_error", error);
    }
    if s.geometry != Geometry::Smooth {
        let ideal = if s.geometry == Geometry::Parallel {
            1.
        } else {
            s.width / s.gap
        };
        d.add("C_charge", upper);
        d.add("C_energy", 2. * energy);
        d.add("net_charge", lower + upper);
        d.add("fringe_excess", upper / ideal - 1.);
        let charge_limit = (100. * s.tolerance.max(1e-11) * n as Real)
            .max(8. * Real::EPSILON * n as Real * upper.abs().max(1.));
        d.add("charge_limit", charge_limit);
        require(
            (2. * energy - upper).abs() < charge_limit,
            &format!(
                "charge {} and energy {} disagree beyond {}",
                upper,
                2. * energy,
                charge_limit
            ),
        )?;
    }
    Ok(d)
}
