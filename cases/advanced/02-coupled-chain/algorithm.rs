use wishbone::{
    analysis::{Direction, Fourier, Normalization},
    discrete::Boundary,
    prelude::{Axis, Family, NEW_OBJ, Pairing, Scalar, Tensor, Values, Vector},
    runtime::CPU,
    storage::IntoStorage,
    types::ResultIn,
};
type Field = Tensor<wishbone::prelude::Real, DType, 2>;

struct Chain {
    position: Field,
    velocity: Field,
    sources: usize,
}
impl Chain {
    fn new(n: usize, translated: bool) -> Result<Self> {
        let sources = if translated { n + 2 } else { 3 };
        let axes = [Axis::new(n, None), Axis::new(sources, None)];
        let mut x = Vec::with_capacity(n * sources);
        let mut v = Vec::with_capacity(n * sources);
        let packet = wave_packet(n);
        for i in 0..n {
            let (position, velocity) = packet(i);
            for source in 0..sources {
                let (q, u) = match source {
                    1 => (position.re, velocity.re),
                    2 => (position.im, velocity.im),
                    _ => (pulse(i, source.saturating_sub(2), n), 0.),
                };
                x.push(q.scalar());
                v.push(u.scalar());
            }
        }
        Ok(Self {
            position: Tensor::new(axes.clone(), Values(x))?,
            velocity: Tensor::new(axes, Values(v))?,
            sources,
        })
    }

    // The first axis is periodic. All independent excitations advance in one batch.
    fn advance(&mut self, h: Real, k_over_m: Real, require_gpu: bool) -> Result<()> {
        let execution = placement(require_gpu);
        let two = (2. as Real).scalar();
        let factor = (h * k_over_m).scalar();
        let kick = (&self.position)
            .result_in(NEW_OBJ)
            .execute_on(execution)
            .stencil([Boundary::PERIODIC, Boundary::CLAMP], |p| {
                p.offset([-1, 0])
                    .scalar_addition(p.offset([1, 0]))
                    .scalar_subtraction(p.offset([0, 0]).scalar_multiplication(&two))
                    .scalar_multiplication(&factor)
            })?
            .finish();
        let v = (&self.velocity)
            .result_in(NEW_OBJ)
            .execute_on(execution)
            .componentwise_addition(&kick, Pairing::ALIGNED)?
            .finish();
        // Round h * v before adding x, in the same order as the split drift.
        let x = (&v)
            .result_in(NEW_OBJ)
            .execute_on(execution)
            .linear_combination(
                &h.scalar(),
                [(&(1. as Real).scalar(), &self.position, Pairing::ALIGNED)],
            )?
            .finish();
        self.position = x;
        self.velocity = v;
        Ok(())
    }
}

/// One unscaled complex transform per mode, with time on the final axis.
/// Keep the original full spectrum and rounding path for the peak search.
fn mode_powers(signals: &[Vec<(Real, Real)>], samples: usize) -> Result<Vec<Real>> {
    let axis = Axis::new(samples, None);
    let plan = Fourier::<DType>::new(&axis, Normalization::Inverse)?;
    let zero = (0. as Real).scalar();
    let values = signals
        .iter()
        .flatten()
        .map(|&(_, x)| Scalar::new([x.scalar(), zero]))
        .collect::<Vec<_>>();
    let modes: Family<Vector<wishbone::prelude::Complex, DType>> =
        Family::new(Axis::new(signals.len(), None), axis, Values(values))?;
    let spectra = (&modes)
        .result_in(NEW_OBJ)
        .execute_on(CPU)
        .fourier_transform(&plan, Direction::Forward)?
        .finish();
    Ok(spectra
        .into_tensor()
        .into_storage()
        .0
        .iter()
        .map(|z| {
            let [re, im] = z.components();
            Complex::new(re.native(), im.native()).norm_sqr()
        })
        .collect())
}

/// A unit displacement with the uniform translation mode removed.
fn pulse(site: usize, origin: usize, n: usize) -> Real {
    Real::from(site == origin) - 1. / n as Real
}

/// Superpose positive-frequency modes to form a traveling packet.
fn wave_packet(n: usize) -> impl Fn(usize) -> (Complex, Complex) {
    let carrier = n / 4;
    let modes: Samples<_> = (1..n / 2)
        .map(|j| {
            let q = TAU * j as Real / n as Real;
            (
                q,
                2. * (q / 2.).sin(),
                (-0.5 * ((j as Real - carrier as Real) / 1.35).powi(2)).exp(),
            )
        })
        .collect();
    move |i| {
        let mut z = Complex::default();
        let mut w = z;
        for &(q, omega, a) in &modes {
            let f = phase(q * (i as Real - n as Real / 4.)) * a;
            z += f;
            w += f * Complex::new(0., -omega);
        }
        (z, w)
    }
}

/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    require_gpu: bool,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let (n, h) = (s.n, s.step);
    require(h < 1., "chain step rounds to the stability limit")?;
    let stiffness = square::<Real>(n, |i, j| {
        if i == j {
            2.
        } else if (i + 1) % n == j || (j + 1) % n == i {
            -1.
        } else {
            0.
        }
    })?;
    let eigen = (&stiffness)
        .result_in(NEW_OBJ)
        .symmetric_eigenpairs()?
        .finish();
    let mut d = Data::default();
    let mut residual = Real::default();
    let mut bins = [0usize; 12];
    let mut frequencies = Vec::with_capacity(n);
    for pair in eigen {
        let l = pair.value.native();
        frequencies.push(l);
        let v = samples::<Real>(pair.vector);
        for i in 0..n {
            residual = residual.max(((2. - l) * v[i] - v[(i + 1) % n] - v[(i + n - 1) % n]).abs());
        }
        bins[((l.max(0.).sqrt() * 6.) as usize).min(11)] += 1;
    }
    for (i, count) in bins.iter().enumerate() {
        d.point(
            "density of states",
            (i as Real + 0.5) / 6.,
            *count as Real * 6. / n as Real,
        );
    }
    let mode_limit = (32. * (n as Real).sqrt() * Real::EPSILON).max(1e-9);
    d.add("mode_limit", mode_limit);
    require(
        residual < mode_limit && frequencies[0].abs() < mode_limit,
        "invalid normal modes",
    )?;
    d.add("eigen_residual", residual);
    d.count("n", n);
    d.add("h", h);
    let mut translation_error = Real::default();
    let mut state = Chain::new(n, s.translated_pulses)?;
    let basis = ndarray::Array2::from_shape_fn((n / 2, n), |(j, i)| {
        (TAU * (i * (j + 1)) as Real / n as Real).cos()
    });
    let mut signals = vec![Vec::with_capacity(s.steps / s.stride); n / 2];
    for step in (0..s.steps).step_by(s.stride) {
        if step > 0 && (step / s.stride).is_multiple_of(32) {
            progress().await;
        }
        {
            let snapshot = (&state.position).result_in(NEW_OBJ).copy()?.finish();
            let x = snapshot
                .into_storage()
                .0
                .iter()
                .map(Real::read)
                .collect::<Vec<_>>();
            let value = |i: usize, source: usize| x[i * state.sources + source];
            let pulse_at = |i, shift| value(i, if shift == 0 { 0 } else { shift + 2 });
            let t = step as Real * h;
            if s.translated_pulses {
                for i in 0..n {
                    for shift in 1..n {
                        let reference = pulse_at((i + n - shift) % n, 0);
                        let shifted = pulse_at(i, shift);
                        require(
                            shifted.is_finite() && reference.is_finite(),
                            "nonfinite pulse",
                        )?;
                        translation_error = translation_error.max((shifted - reference).abs());
                    }
                }
                d.point("maximum translation error", t, translation_error);
            }
            for (j, signal) in signals.iter_mut().enumerate() {
                let val: Real = basis
                    .row(j)
                    .iter()
                    .enumerate()
                    .map(|(i, w)| pulse_at(i, 0) * w)
                    .sum();
                signal.push((t, val));
            }
            if t < n as Real * 0.42 {
                let z: Complex = (0..n)
                    .map(|i| {
                        phase(TAU * i as Real / n as Real)
                            * (value(i, 1).powi(2) + value(i, 2).powi(2))
                    })
                    .sum();
                d.point(
                    "packet center",
                    t,
                    z.arg().rem_euclid(TAU) * n as Real / TAU,
                );
            }
            if step % (s.steps / 16).max(1) == 0 {
                for i in 0..n {
                    d.point(
                        &format!("displacement step {step}"),
                        i as Real,
                        pulse_at(i, 0),
                    );
                }
            }
        }
        for _ in 0..s.stride {
            state.advance(h, 1., require_gpu)?;
        }
    }
    if s.translated_pulses {
        require(translation_error < 1e-8, "translated pulses disagree")?;
        d.count("pulse_origins", n);
        d.add("translation_error", translation_error);
    }
    let mut slope = Vec::new();
    let samples = s.steps / s.stride;
    let spectra = mode_powers(&signals, samples)?;
    let resolution = TAU / (s.steps as Real * h);
    for (j, (series, powers)) in signals
        .iter()
        .zip(spectra.chunks_exact(samples))
        .enumerate()
    {
        let q = TAU * (j + 1) as Real / n as Real;
        let peak = (1..=powers.len() / 2)
            .max_by(|&a, &b| powers[a].total_cmp(&powers[b]))
            .unwrap();
        for (i, &power) in powers.iter().enumerate().take(powers.len() / 2 + 1) {
            d.point(
                &format!("power mode {}", j + 1),
                i as Real * resolution,
                power,
            );
        }
        let omega = TAU / period(series, 0.)?;
        d.point("dispersion", q, omega);
        d.point("spectral peak", q, peak as Real * resolution);
        d.point("eigenfrequency", q, frequencies[2 * j + 1].max(0.).sqrt());
        d.point("analytic", q, 2. * (q / 2.).sin());
        if j < 3 {
            slope.push((q, omega));
        }
    }
    d.add("frequency_bin", resolution);
    d.add("sound_speed", fit(&slope).ok_or("no sound fit")?.slope);
    d.add(
        "group_velocity",
        fit(&d.curves["packet center"])
            .ok_or("no packet fit")?
            .slope,
    );
    d.add("group_reference", (PI / 4.).cos());
    Ok(d)
}

#[test]
fn kick_precedes_drift() -> Result<()> {
    Execution::standalone(Precision::Double)?;
    let axes = [Axis::new(3, None), Axis::new(1, None)];
    let mut state = Chain {
        position: Field::new(axes.clone(), Values([1. as Real, 2., 0.].map(Real::scalar)))?,
        velocity: Field::new(axes, Values([-2. as Real, 0.5, 1.].map(Real::scalar)))?,
        sources: 1,
    };
    state.advance(0.25, 4. / 2., false)?;
    assert_eq!(
        state
            .velocity
            .read_component(wishbone::prelude::Flat(2))?
            .native(),
        -1.
    );
    assert_eq!(
        state
            .position
            .read_component(wishbone::prelude::Flat(2))?
            .native(),
        1.75
    );
    Ok(())
}

#[test]
fn drift_rounds_the_product_before_adding_position() -> Result<()> {
    use wishbone::prelude::{Fill, Flat};
    Execution::standalone(Precision::Double)?;
    // h * v = 1 - delta² rounds to one. Fusing the addition would retain -delta².
    let delta = if Real::MANTISSA_DIGITS == 24 {
        (2. as Real).powi(-13)
    } else {
        (2. as Real).powi(-27)
    };
    let axes = [Axis::new(3, None), Axis::new(1, None)];
    let mut state = Chain {
        position: Field::new(axes.clone(), Fill((-1. as Real).scalar()))?,
        velocity: Field::new(axes, Fill((2. * (1. - delta)).scalar()))?,
        sources: 1,
    };
    state.advance((1. + delta) / 2., 1., false)?;
    assert_eq!(state.position.read_component(Flat(2))?.native(), 0.);
    Ok(())
}

#[test]
fn mode_transform_keeps_members_separate_and_in_order() -> Result<()> {
    Execution::standalone(Precision::Double)?;
    let impulse = (0..8).map(|i| (i as Real, Real::from(i == 0))).collect();
    let alternating = (0..8)
        .map(|i| (i as Real, if i % 2 == 0 { 1. } else { -1. }))
        .collect();
    let powers = mode_powers(&[impulse, alternating], 8)?;
    assert_eq!(&powers[..8], &[1.; 8]);
    assert_eq!(&powers[8..], &[0., 0., 0., 0., 64., 0., 0., 0.]);
    Ok(())
}
