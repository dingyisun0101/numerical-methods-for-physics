use crate::wave::wave;
use wishbone::{
    analysis::{Direction, Fourier, Grid, Nodes, Normalization},
    discrete::Boundary,
    prelude::{Axis, NEW_OBJ, Pairing, Tensor},
    runtime::CPU,
    storage::IntoStorage,
    types::ResultIn,
};
type Field = Tensor<wishbone::prelude::Real, DType, 1>;
fn advance(field: &Field, ratio: Real, require_gpu: bool) -> Result<Field> {
    let ratio = ratio.scalar();
    let two = (2. as Real).scalar();
    Ok(field
        .result_in(NEW_OBJ)
        .execute_on(placement(require_gpu))
        .stencil([Boundary::PERIODIC], |p| {
            let laplacian = p
                .offset([-1])
                .scalar_addition(p.offset([1]))
                .scalar_subtraction(p.offset([0]).scalar_multiplication(&two));
            p.offset([0])
                .scalar_addition(laplacian.scalar_multiplication(&ratio))
        })?
        .finish())
}

/// Fourier amplification of one discrete mode over a time step.
fn amplification(method: Method, z: Real) -> Real {
    match method {
        Method::Forward => 1. - z,
        Method::Midpoint => (1. - z / 2.) / (1. + z / 2.),
        Method::Exact => (-z).exp(),
    }
}

/// An alternating field changes only in amplitude. Evaluate that scalar
/// recurrence independently of the grid, its edge policy and the executor.
fn check_alternating(s: &Settings<Real>, field: &[Real], d: &mut Data) -> Result<()> {
    let multiplier = 1. - 4. * s.ratio;
    let amplitude = (0..s.steps).fold(1., |a, _| a * multiplier);
    let limit = (8. * s.steps as Real * Real::EPSILON).clamp(1e-10, 0.01);
    let mut error = Real::default();
    for (i, &actual) in field.iter().enumerate() {
        let expected = if (i + s.n / 2).is_multiple_of(2) {
            amplitude
        } else {
            -amplitude
        };
        let difference = (actual - expected).abs();
        require(
            difference < limit * (1. + expected.abs()),
            "alternating field mismatch",
        )?;
        error = error.max(difference);
    }
    d.add("field_limit", limit);
    d.add("field_error", error);
    Ok(())
}

pub(crate) fn solve(s: &Settings<Real>, require_gpu: bool) -> Result<Data> {
    let n = s.n;
    let axis = Axis::new(n, None);
    let grid = Grid::<DType>::uniform(
        &axis,
        (-s.length / 2.).scalar(),
        (s.length / 2.).scalar(),
        Nodes::Periodic,
    )?;
    let a = grid.spacing().native();
    let dt = s.ratio * a * a;
    require(dt > 0. && dt.is_finite(), "unresolved thermal time step")?;
    let mode = match s.mode {
        Excitation::Mode(j) => Some(j),
        Excitation::Profile(Profile::Pulse) => None,
    };
    let q = mode.map(|j| TAU * j as Real / s.length);
    let lambda = |j: usize| 4. * (PI * j as Real / n as Real).sin().powi(2) / a.powi(2);
    let factor = |j: usize| amplification(s.method, dt * lambda(j));
    let x = samples::<Real>(grid.coordinates()?);
    let initial: Vec<_> = x
        .iter()
        .map(|&x| match q {
            Some(k) => (k * x).cos(),
            None => (-x * x / 0.5).exp(),
        })
        .collect();
    let start = mean(&initial);
    let mut d = Data::default();
    let mut drift = Real::default();
    let mut observe = |d: &mut Data, step: usize, u: &[Real]| -> Result<()> {
        let t = dt * step as Real;
        drift = drift.max((mean(u) - start).abs());
        let signal = match q {
            None => x.iter().zip(u).map(|(x, y)| x * x * y).sum::<Real>() / u.iter().sum::<Real>(),
            Some(k) => {
                x.iter()
                    .zip(u)
                    .map(|(x, y)| (x * k).cos() * y)
                    .sum::<Real>()
                    / if mode == Some(n / 2) && n.is_multiple_of(2) {
                        n as Real
                    } else {
                        n as Real / 2.
                    }
            }
        };
        d.point("signal", t, signal);
        if step.is_multiple_of((s.steps / 8).max(1)) {
            for (&a, &b) in x.iter().zip(u) {
                d.point(&format!("temperature step {step}"), a, b);
            }
        }
        Ok(())
    };
    observe(&mut d, 0, &initial)?;
    if s.method == Method::Forward {
        let mut field = vector(&initial)?.into_tensor();
        for step in 1..=s.steps {
            field = advance(&field, s.ratio, require_gpu)?;
            let snapshot = (&field).result_in(NEW_OBJ).copy()?.finish();
            let temperature = snapshot
                .into_storage()
                .0
                .iter()
                .map(Real::read)
                .collect::<Vec<_>>();
            observe(&mut d, step, &temperature)?;
            if step == s.steps && mode.is_some_and(|j| 2 * j == n) {
                check_alternating(s, &temperature, &mut d)?;
            }
        }
    } else {
        let plan = Fourier::<DType>::new(&axis, Normalization::Inverse)?;
        let factors: Vec<_> = (0..n).map(factor).collect();
        let input: Vec<_> = initial.iter().map(|&t| Complex::new(t, 0.)).collect();
        let coefficients = (&wave(&input)?)
            .result_in(NEW_OBJ)
            .fourier_transform(&plan, Direction::Forward)?
            .finish();
        for step in 1..=s.steps {
            // Each sample uses the original spectrum and the full time multiplier.
            let weights: Vec<_> = factors
                .iter()
                .map(|f| Complex::new(f.powf(step as Real), 0.))
                .collect();
            let output = (&coefficients)
                .result_in(NEW_OBJ)
                .execute_on(placement(require_gpu))
                .componentwise_multiplication(&wave(&weights)?, Pairing::ALIGNED)?
                .execute_on(CPU)
                .fourier_transform(&plan, Direction::Inverse)?
                .finish();
            let temperature: Vec<_> = output
                .into_tensor()
                .into_storage()
                .0
                .iter()
                .map(|z| z.components()[0].native())
                .collect();
            observe(&mut d, step, &temperature)?;
        }
    }
    let y = &d.curves["signal"];
    if let Some(j) = mode {
        let g = y[1].1 / y[0].1;
        let decay: Points = y
            .iter()
            .filter(|p| p.1.abs() > 1e-9)
            .map(|p| (p.0, p.1.abs().ln()))
            .collect();
        let rate = -statistics::linear_fit(&decay)?.slope;
        d.add("D", rate / lambda(j));
        d.add("q", TAU * j as Real / s.length);
        d.add("rate", rate);
        d.add("one_step", g);
        d.add("expected", factor(j));
        let multiplier_limit = (4. * n as Real * Real::EPSILON).clamp(1e-10, 0.001);
        d.add("multiplier_limit", multiplier_limit);
        require(
            (g - factor(j)).abs() < multiplier_limit,
            "incorrect heat multiplier",
        )?;
    } else {
        let diffusivity = statistics::linear_fit(y)?.slope / 2.;
        d.add("D", diffusivity);
    }
    d.add("ratio", s.ratio);
    d.add("mean_drift", drift);
    d.add("h", dt);
    d.add("dx", a);
    d.count("steps", s.steps);
    Ok(d)
}

#[test]
fn constant_gradient_has_zero_diffusion() -> Result<()> {
    Execution::standalone(Precision::Double)?;
    let field = vector(&[2. as Real, 4., 6.])?.into_tensor();
    assert_eq!(
        advance(&field, 0.25, false)?
            .read_component(wishbone::prelude::Flat(2))?
            .native(),
        4.
    );
    Ok(())
}

#[test]
fn periodic_impulse_and_alternating_modes() -> Result<()> {
    Execution::standalone(Precision::Double)?;
    let field = vector(&[1. as Real, 0., 0., 0.])?.into_tensor();
    let pulse = advance(&field, 0.25, false)?;
    assert_eq!(
        pulse
            .into_storage()
            .0
            .iter()
            .map(Real::read)
            .collect::<Vec<_>>(),
        [0.5, 0.25, 0., 0.25]
    );
    for ratio in [0.375, 0.625] {
        let initial = [-1. as Real, 1., -1., 1., -1., 1.];
        let mut current = vector(&initial)?.into_tensor();
        for _ in 0..5 {
            current = advance(&current, ratio, false)?;
        }
        let expected = initial.map(|v| v * (1. - 4. * ratio).powi(5));
        assert_eq!(
            current
                .into_storage()
                .0
                .iter()
                .map(Real::read)
                .collect::<Vec<_>>(),
            expected
        );
    }
    Ok(())
}
