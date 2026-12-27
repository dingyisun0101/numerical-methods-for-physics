/// Inverse iteration suppresses high-frequency errors in the four low modes.
/// The positive Dirichlet matrix admits a tridiagonal factorization without
/// pivoting. Evaluate the Rayleigh quotient as a sum of bond energies.
fn refine_low_modes(
    modes: &mut Samples<staged_math::calculus::Eigenpair<Real>>,
    potential: &Vector<Real>,
    coupling: Real,
) -> Result<()> {
    let n = potential.len();
    let inverse = DifferenceOperator::new(potential.clone(), -coupling)?.factor()?;
    for j in 0..4 {
        let mut v = modes[j].vector.clone();
        for _ in 0..2 {
            v = inverse.solve(&v)?;
            for mode in modes.iter().take(j) {
                let projection = v.dot(&mode.vector)?;
                for i in potential.axis().indices() {
                    v[i] -= projection * mode.vector[i];
                }
            }
            let norm = v.norm_squared().sqrt();
            for x in v.iter_mut() {
                *x /= norm;
            }
        }
        let bonds = v[0].powi(2)
            + v[n - 1].powi(2)
            + v.adjacent().map(|(a, b)| (a - b).powi(2)).sum::<Real>();
        modes[j].value =
            coupling * bonds + v.paired(potential)?.map(|(x, p)| p * x * x).sum::<Real>();
        modes[j].vector = v;
    }
    Ok(())
}

use staged_math::{
    calculus::{Grid, Nodes},
    linear::DifferenceOperator,
};
pub(crate) fn solve(s: &Settings<Real>) -> Result<Data> {
    require(
        s.length > s.width,
        "well width is unresolved at this precision",
    )?;
    let n = s.n;
    let box_grid = Grid::uniform(
        "position",
        n,
        -s.length / 2.,
        s.length / 2.,
        Nodes::Interior,
    )?;
    let a = box_grid.spacing();
    let x = box_grid
        .axis()
        .vector(|i| a * (i + 1) as Real - s.length / 2.);
    let off = -0.5 / a.powi(2);
    let potential = x.map(|q| if q.abs() < s.width / 2. { s.height } else { 0. });
    let hamiltonian = DifferenceOperator::new(potential.clone(), off)?;
    let mut eigen = hamiltonian.matrix()?.eigenpairs()?;
    // Compare the roundoff scale of a matrix entry with the box spectrum check.
    if Real::EPSILON / a.powi(2) > 1e-8 {
        refine_low_modes(&mut eigen, &potential, -off)?;
    }
    let mut d = Data::default();
    let mut worst = Real::default();
    for (j, mode) in eigen.iter().enumerate() {
        let (e, v) = (&mode.value, &mode.vector);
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
                worst = worst.max((((potential[i] - 2. * off) - e) * v[i] + off * neighbors).abs());
                d.point(&format!("eigenfunction {j}"), x[i], v[i] / a.sqrt());
            }
        }
    }
    let gap = eigen[1].value - eigen[0].value;
    require(
        gap > 100. * worst && d["parity_0"] > 0.99 && d["parity_1"] < -0.99,
        "unresolved even/odd pair",
    )?;
    d.add("length", s.length);
    d.add("a", a);
    d.add("height", s.height);
    d.add("width", s.width);
    d.add("gap", gap);
    d.add("energy_1", eigen[0].value);
    if s.height == 0. {
        d.add(
            "grid_error",
            (eigen[0].value - PI.powi(2) / (2. * s.length.powi(2))).abs(),
        );
    }
    d.add("residual", worst);
    d.add("predicted_period", TAU / gap);
    let sign = (0..n / 2)
        .map(|i| eigen[0].vector[i] * eigen[1].vector[i])
        .sum::<Real>()
        .signum();
    // sqrt(a)-weighted amplitudes have unit Euclidean norm.
    let mut psi = x.axis().vector(|i| {
        Complex::new(
            (eigen[0].vector[i] + sign * eigen[1].vector[i]) / Real::sqrt(2.),
            0.,
        )
    });
    // i dψ/dt = Hψ, with Dirichlet walls.
    let mut midpoint = DifferenceOperator::new(
        potential.map(|&v| Complex::new(v, 0.)),
        Complex::new(off, 0.),
    )?
    .midpoint(Complex::new(0., -1.), s.step)?;
    let mut err = Real::default();
    for t in 0..=s.steps {
        if t > 0 {
            midpoint.advance(&mut psi)?;
        }
        if t % 4 == 0 {
            let left = psi.iter().take(n / 2).map(|z| z.norm_sqr()).sum::<Real>()
                + if n % 2 == 1 {
                    psi[n / 2].norm_sqr() / 2.
                } else {
                    0.
                };
            d.point("left probability", t as Real * s.step, left);
            err = err.max((psi.mass(1.)? - 1.).abs());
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
