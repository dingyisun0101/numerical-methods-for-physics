use crate::wave::{amplitudes, wave};
use wishbone::{
    analysis::{Direction, Fourier, Normalization},
    prelude::{Axis, NEW_OBJ, Pairing, SAME_OBJ},
    types::ResultIn,
};

fn transform(
    plan: &Fourier<DType>,
    values: &[Complex],
    direction: Direction,
) -> Result<Vec<Complex>> {
    Ok(amplitudes::<Real>(
        (&wave(values)?)
            .result_in(NEW_OBJ)
            .fourier_transform(plan, direction)?
            .finish(),
    ))
}

fn stationary(e: Real, v: Real, b: Real) -> Real {
    if v == 0. || b == 0. {
        return 1.;
    }
    if e <= 0. {
        return 0.;
    }
    let z = (2. * (e - v).abs()).sqrt() * b;
    let ratio = if z < 1e-7 {
        2. * b * b
    } else {
        (if e > v { z.sin() } else { z.sinh() }).powi(2) / (e - v).abs()
    };
    (1. + v * v * ratio / (4. * e)).recip()
}
/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    require_gpu: bool,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let (n, a, h) = (s.n, s.dx, s.step);
    require(
        s.k * a < crate::common::PI as Real,
        "carrier reaches Nyquist at this precision",
    )?;
    let mut d = Data::default();
    let fourier = Fourier::<DType>::new(&Axis::new(n, None), Normalization::Inverse)?;
    let x: Vec<_> = (0..n)
        .map(|i| a * (i as Real - n as Real / 2. + 0.5))
        .collect();
    let momentum = samples::<Real>(fourier.wave_numbers(a.scalar())?);
    let energy: Vec<_> = momentum
        .iter()
        .map(|&k| (1. - (k * a).cos()) / a.powi(2))
        .collect();
    let mut initial: Vec<_> = x
        .iter()
        .map(|&x| phase(s.k * x) * (-(x + 38.).powi(2) / (4. * s.sigma.powi(2))).exp())
        .collect();
    let norm = (a * initial.iter().map(|z| z.norm_sqr()).sum::<Real>()).sqrt();
    require(norm > 0. && norm.is_finite(), "unresolved initial wave")?;
    for z in &mut initial {
        *z /= norm;
    }
    let spec = transform(&fourier, &initial, Direction::Forward)?;
    let (mut neg, mut high, mut avg) = (0., 0., 0.);
    for (i, v) in spec.iter().enumerate() {
        let w = v.norm_sqr() * a / n as Real;
        if momentum[i] < 0. {
            neg += w;
        } else {
            if energy[i] > s.height {
                high += w;
            }
            avg += w * stationary(momentum[i].powi(2) / 2., s.height, s.width);
        }
    }
    // For small validation grids, diagonalize an independently assembled cyclic
    // Hamiltonian. This checks the phase and the potential half steps together.
    let reference = if n <= 160 && s.height > 0. {
        let hamiltonian = square(n, |i, j| {
            if i == j {
                a.powi(-2)
                    + if (0.0..s.width).contains(&x[i]) {
                        s.height
                    } else {
                        0.
                    }
            } else if (i + 1) % n == j || (j + 1) % n == i {
                -0.5 / a.powi(2)
            } else {
                0.
            }
        })?;
        let mut exact = vec![Complex::default(); n];
        for mode in (&hamiltonian)
            .result_in(NEW_OBJ)
            .symmetric_eigenpairs()?
            .finish()
        {
            let basis = samples::<Real>(mode.vector);
            let weight = basis
                .iter()
                .zip(&initial)
                .map(|(&x, &z)| z * x)
                .sum::<Complex>()
                * phase(-h * s.steps as Real * mode.value.native());
            for i in 0..n {
                exact[i] += weight * basis[i];
            }
        }
        Some(exact)
    } else {
        None
    };
    // Strang splitting, V/2 then T in Fourier space then V/2 again.
    let potential_half: Vec<_> = x
        .iter()
        .map(|&q| {
            phase(if (0.0..s.width).contains(&q) {
                -s.height * h / 2.
            } else {
                0.
            })
        })
        .collect();
    let kinetic_step: Vec<_> = energy.iter().map(|&e| phase(-h * e)).collect();
    let potential = wave(&potential_half)?;
    let kinetic = wave(&kinetic_step)?;
    let mut state = wave(&initial)?;
    let execution = placement(require_gpu);
    // The split step applies two transforms per step. Bound accumulated roundoff.
    let norm_limit = (4. * s.steps as Real * Real::EPSILON).clamp(1e-7, 0.01);
    d.add("norm_limit", norm_limit);
    let mut worst = Real::default();
    let mut previous = 0;
    for t in (0..s.steps).step_by(s.steps / 40).chain([s.steps]) {
        if t > 0 {
            progress().await;
        }
        for _ in previous..t {
            (&mut state)
                .result_in(SAME_OBJ)
                .execute_on(execution)
                .componentwise_multiplication(&potential, Pairing::ALIGNED)?
                .execute_on(execution)
                .fourier_transform(&fourier, Direction::Forward)?
                .execute_on(execution)
                .componentwise_multiplication(&kinetic, Pairing::ALIGNED)?
                .execute_on(execution)
                .fourier_transform(&fourier, Direction::Inverse)?
                .execute_on(execution)
                .componentwise_multiplication(&potential, Pairing::ALIGNED)?
                .finish();
        }
        let wave = amplitudes::<Real>((&state).result_in(NEW_OBJ).copy()?.finish());
        previous = t;
        let (mut reflected, mut barrier, mut transmitted, mut edge) = (0., 0., 0., 0.);
        for (&q, v) in x.iter().zip(&wave) {
            let w = v.norm_sqr();
            if q < 0. {
                reflected += a * w;
            } else if q < s.width {
                barrier += a * w;
            } else {
                transmitted += a * w;
            }
            if q.abs() > n as Real * a / 2. - 5. {
                edge += a * w;
            }
            if t == 0 || t == s.steps || t == s.steps / 2 {
                d.point(&format!("density step {t}"), q, w);
            }
        }
        worst = worst.max((reflected + barrier + transmitted - 1.).abs());
        for (name, p) in [("R", reflected), ("B", barrier), ("T", transmitted)] {
            d.point(name, t as Real * h, p);
            d.add(name, p);
        }
        d.point("boundary mass", t as Real * h, edge);
        if t == s.steps {
            if let Some(exact) = &reference {
                let error = (a * wave
                    .iter()
                    .zip(exact)
                    .map(|(&z, &y)| (z - y).norm_sqr())
                    .sum::<Real>())
                .sqrt();
                d.add("eigenmode_error", error);
            }
            let outgoing: Vec<_> = (0..n)
                .map(|i| {
                    if x[i] >= s.width {
                        wave[i]
                    } else {
                        Complex::default()
                    }
                })
                .collect();
            let transmitted = transform(&fourier, &outgoing, Direction::Forward)?;
            d.add(
                "outgoing_above_barrier",
                transmitted
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| energy[*i] > s.height)
                    .map(|(_, z)| z.norm_sqr() * a / n as Real)
                    .sum(),
            );
            if s.height == 0. {
                let free: Vec<_> = (0..n)
                    .map(|i| spec[i] * phase(-h * t as Real * energy[i]))
                    .collect();
                let exact = transform(&fourier, &free, Direction::Inverse)?;
                let err = (a * wave
                    .iter()
                    .zip(&exact)
                    .map(|(z, y)| (*z - y).norm_sqr())
                    .sum::<Real>())
                .sqrt();
                require(err < norm_limit, "free propagation phase mismatch")?;
                d.add("phase_error", err);
            }
        }
    }
    let tail = &d.curves["T"];
    d.add(
        "plateau_change",
        (tail.last().unwrap().1 - tail[tail.len() - 4].1).abs(),
    );
    d.add("width", s.width);
    d.add("sigma", s.sigma);
    d.add("energy", s.k.powi(2) / 2.);
    d.add("height", s.height);
    d.add("negative_momentum", neg);
    d.add("incident_above_barrier", high);
    d.add("continuum_average", avg);
    d.add("norm_error", worst);
    require(worst < norm_limit, "scattering probability lost")?;
    Ok(d)
}
