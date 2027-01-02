use wishbone_physics::{
    Mass, TimeStep,
    thermal::{Bath, FrictionRate, ThermalEnergy},
};
/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    seed: u64,
    gpu: bool,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let n = s.n;
    let h = s.step;
    let random = rng(seed)?;
    let bath = Bath::<DType> {
        rate: FrictionRate::new(s.gamma.scalar())?,
        energy: ThermalEnergy::new(s.temperature.scalar())?,
    }
    .velocity_step(
        Mass::new((1. as Real).scalar())?,
        TimeStep::new(h.scalar())?,
    )?;
    let (decay, sigma) = (bath.decay.native(), bath.deviation.native());
    let initial = normal(&random, 1, 0, n, 1, s.temperature.sqrt())?;
    let mut position = vec![0.; n];
    let mut thermal = initial.clone();
    let mut from_rest = vec![0.; n];
    let mut d = Data::default();
    let mut integral = 0.;
    let mut last = 0.;
    let mut peak = 0.;
    for t in 0..=s.steps {
        if t > 0 && t.is_multiple_of(16) {
            progress().await;
        }
        if t > 0 {
            let noise = normal(
                &random,
                2,
                t - 1,
                n.checked_mul(2).ok_or("particle count overflow")?,
                1,
                1. as Real,
            )?;
            let impulses = scaled(&noise, sigma, gpu)?;
            let (warm, cold) = impulses.split_at(n);
            for i in 0..n {
                let velocity = thermal[i] * decay + warm[i];
                position[i] += h * (thermal[i] + velocity) / 2.;
                thermal[i] = velocity;
                from_rest[i] = from_rest[i] * decay + cold[i];
            }
        }
        let time = t as Real * h;
        let norm = |v: &[Real]| v.iter().map(|x| x * x).sum::<Real>() / n as Real;
        let corr = initial
            .iter()
            .zip(&thermal)
            .map(|(x, v)| x * v)
            .sum::<Real>()
            / n as Real;
        let msd = norm(&position);
        let cold = norm(&from_rest);
        if t > 0 && time * s.gamma <= 5. {
            integral += (last + corr) * h / 2.;
        }
        if time * s.gamma <= 3. {
            peak = integral;
        }
        last = corr;
        d.point("MSD", time, msd);
        d.point("correlation", time, corr);
        d.point("from rest", time, cold);
        d.point(
            "thermal prediction",
            time,
            s.temperature * (1. - (-2. * time * s.gamma).exp()),
        );
        d.point(
            "continuum MSD",
            time,
            2. * s.temperature * (time * s.gamma + (-time * s.gamma).exp_m1()) / s.gamma.powi(2),
        );
    }
    let ms = &d.curves["MSD"];
    let slope = |lo: Real, hi: Real| {
        power(
            ms.iter()
                .copied()
                .filter(|(t, _)| *t > 0. && (lo..=hi).contains(&(t * s.gamma))),
        )
    };
    let early = slope(0., 0.35);
    let late = slope(8., Real::INFINITY);
    let diff = fit(&ms
        .iter()
        .copied()
        .filter(|(t, _)| t * s.gamma >= 6.)
        .collect::<Points>())
    .ok_or("no late window")?
    .slope
        / 2.;
    let decay = fit(&d.curves["correlation"]
        .iter()
        .filter(|(t, y)| *y > 0. && t * s.gamma <= 1.5)
        .map(|(t, y)| (*t, y.ln()))
        .collect::<Points>())
    .ok_or("no relaxation window")?
    .slope;
    let mut hist = [0.; 32];
    for &v in &initial {
        let k = (v / s.temperature.sqrt() + 4.) * 4.;
        if (0.0..32.).contains(&k) {
            hist[k as usize] += 4. / n as Real;
        }
    }
    for (k, &p) in hist.iter().enumerate() {
        d.point("standardized histogram", (k as Real + 0.5) / 4. - 4., p);
    }
    d.add("gamma", s.gamma);
    d.add("temperature", s.temperature);
    d.count("n", n);
    d.count("replica", s.replica);
    d.count("steps", s.steps);
    d.add("D_msd", diff);
    d.add("D_gk", integral);
    d.add("D_gk_short", peak);
    d.add("D_reference", s.temperature / s.gamma);
    if decay < 0. {
        d.add("tau", -1. / decay);
    } else {
        d.missing("tau", "correlation did not decay");
    }
    for (name, value) in [("early_power", early), ("late_power", late)] {
        if let Some(v) = value {
            d.add(name, v);
        } else {
            d.missing(name, "insufficient positive displacement data");
        }
    }
    d.add("h", h);
    d.add(
        "equipartition",
        d.curves["correlation"][0].1 / s.temperature,
    );
    Ok(d)
}
