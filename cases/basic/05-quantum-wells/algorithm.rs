use crate::wave::wave;
use wishbone::analysis::{Grid, Nodes, Tridiagonal};
use wishbone::prelude::{Axis, NEW_OBJ, SAME_OBJ};
use wishbone::storage::IntoStorage;
use wishbone::types::ResultIn;
struct Mode {
    value: Real,
    vector: Vec<Real>,
}

/// Inverse iteration suppresses high-frequency errors in the four low modes.
/// The positive Dirichlet matrix admits a tridiagonal factorization without
/// pivoting. Evaluate the Rayleigh quotient as a sum of bond energies.
fn refine_low_modes(modes: &mut [Mode], potential: &[Real], coupling: Real) -> Result<()> {
    let n = potential.len();
    let band = vec![(-coupling).scalar(); n - 1];
    let diagonal: Vec<_> = potential.iter().map(|v| v + 2. * coupling).collect();
    let inverse = Tridiagonal::factor(&band, &vector(&diagonal)?, &band, None)?;
    for j in 0..4 {
        let mut v = modes[j].vector.clone();
        for _ in 0..2 {
            v = samples::<Real>(
                (&vector(&v)?)
                    .result_in(NEW_OBJ)
                    .tridiagonal_solution(&inverse)?
                    .finish(),
            );
            for mode in modes.iter().take(j) {
                let projection = v.iter().zip(&mode.vector).map(|(a, b)| a * b).sum::<Real>();
                for (x, base) in v.iter_mut().zip(&mode.vector) {
                    *x -= projection * base;
                }
            }
            let norm = v.iter().map(|x| x * x).sum::<Real>().sqrt();
            for x in v.iter_mut() {
                *x /= norm;
            }
        }
        let bonds = v[0].powi(2)
            + v[n - 1].powi(2)
            + v.windows(2).map(|w| (w[0] - w[1]).powi(2)).sum::<Real>();
        modes[j].value = coupling * bonds
            + v.iter()
                .zip(potential)
                .map(|(x, p)| p * x * x)
                .sum::<Real>();
        modes[j].vector = v;
    }
    Ok(())
}

pub(crate) fn solve(s: &Settings<Real>, gpu: bool) -> Result<Data> {
    require(
        s.length > s.width,
        "well width is unresolved at this precision",
    )?;
    let n = s.n;
    let box_grid = Grid::<DType>::uniform(
        &Axis::new(n, None),
        (-s.length / 2.).scalar(),
        (s.length / 2.).scalar(),
        Nodes::Interior,
    )?;
    let a = box_grid.spacing().native();
    let x = samples::<Real>(box_grid.coordinates()?);
    let off = -0.5 / a.powi(2);
    let potential: Vec<Real> = x
        .iter()
        .map(|q| if q.abs() < s.width / 2. { s.height } else { 0. })
        .collect();
    let hamiltonian = square(n, |i, j| match i.abs_diff(j) {
        0 => potential[i] - 2. * off,
        1 => off,
        _ => 0.,
    })?;
    let mut eigen: Vec<_> = (&hamiltonian)
        .result_in(NEW_OBJ)
        .symmetric_eigenpairs()?
        .finish()
        .into_iter()
        .map(|e| Mode {
            value: e.value.native(),
            vector: samples::<Real>(e.vector),
        })
        .collect();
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
    let initial: Vec<_> = (0..n)
        .map(|i| {
            Complex::new(
                (eigen[0].vector[i] + sign * eigen[1].vector[i]) / Real::sqrt(2.),
                0.,
            )
        })
        .collect();
    let mut psi = wave(&initial)?;
    // Factor I + i dt H / 2 once. The same operator supplies the right hand side.
    let diagonal: Vec<_> = potential
        .iter()
        .map(|v| Complex::new(0., 2. * off - v))
        .collect();
    let band = vec![
        wishbone::prelude::Scalar::<wishbone::prelude::Complex, DType>::new([
            (0. as Real).scalar(),
            (-off).scalar()
        ]);
        n - 1
    ];
    let midpoint = Tridiagonal::factor(&band, &wave(&diagonal)?, &band, Some(s.step.scalar()))?;
    let mut err = Real::default();
    for t in 0..=s.steps {
        if t > 0 {
            (&mut psi)
                .result_in(SAME_OBJ)
                .tridiagonal_solution(&midpoint)?
                .finish();
        }
        if t % 4 == 0 {
            let (mut left, mut total) = (0., 0.);
            let snapshot = (&psi)
                .result_in(NEW_OBJ)
                .copy()?
                .finish()
                .into_tensor()
                .into_storage()
                .0;
            let parts: Vec<_> = snapshot
                .iter()
                .flat_map(|z| z.components().map(|v| v.native()))
                .collect();
            for (i, pair) in squares(&parts, gpu)?.as_chunks::<2>().0.iter().enumerate() {
                let weight = pair[0] + pair[1];
                total += weight;
                if i < n / 2 {
                    left += weight;
                } else if i == n / 2 && n % 2 == 1 {
                    left += weight / 2.;
                }
            }
            d.point("left probability", t as Real * s.step, left);
            err = err.max((total - 1.).abs());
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
