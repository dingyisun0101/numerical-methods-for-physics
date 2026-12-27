use staged_math::random::{RandomReal, RandomStep};
use staged_physics::BathStep;

// The two velocity ensembles share a draw sequence. Only the initially
// thermal particles need positions for the displacement measurement.
struct Ensemble {
    position: Vec<Real>,
    velocity: Vec<Real>,
    next_velocity: Vec<Real>,
}

struct Sample {
    corr: Real,
    msd: Real,
    cold: Real,
}

impl Ensemble {
    fn sample(&self, initial: &[Real]) -> Sample {
        let n = initial.len();
        let (thermal, from_rest) = self.velocity.split_at(n);
        let corr = initial
            .iter()
            .zip(thermal)
            .map(|(a, b)| a * b)
            .sum::<Real>()
            / n as Real;
        let msd = self.position.iter().map(|x| x * x).sum::<Real>() / n as Real;
        let cold = from_rest.iter().map(|v| v * v).sum::<Real>() / n as Real;
        Sample { corr, msd, cold }
    }

    fn advance(&mut self, bath: BathStep<Real>, step: Real, draws: RandomStep) -> Result<()> {
        bath.apply_indexed(&self.velocity, &mut self.next_velocity, draws, 0, 0)?;
        for (i, x) in self.position.iter_mut().enumerate() {
            *x += step * (self.velocity[i] + self.next_velocity[i]) / 2.;
        }
        std::mem::swap(&mut self.velocity, &mut self.next_velocity);
        Ok(())
    }
}

/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    seed: u64,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let n = s.n;
    let h = s.step;
    let random = rng(seed);
    let bath = LangevinBath::new(FrictionRate(s.gamma), ThermalEnergy(s.temperature))?
        .velocity_step(Mass(1.), TimeStep(h))?;
    let initial: Vec<_> = (0..n)
        .map(|i| s.temperature.sqrt() * Real::normal(random.at(0, 1).event(i as u64, 0)))
        .collect();
    let mut velocity = initial.clone();
    velocity.resize(2 * n, 0.);
    let mut state = Ensemble {
        position: vec![0.; n],
        velocity,
        next_velocity: vec![0.; 2 * n],
    };
    let mut d = Data::default();
    let mut integral = 0.;
    let mut last = 0.;
    let mut peak = 0.;
    for t in 0..=s.steps {
        if t > 0 && t.is_multiple_of(16) {
            progress().await;
        }
        if t > 0 {
            let draws = random.at((t - 1) as u64, 2);
            state.advance(bath, h, draws)?;
        }
        let time = t as Real * h;
        let Sample { corr, msd, cold } = state.sample(&initial);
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
                .filter(|(t, _)| (lo..=hi).contains(&(t * s.gamma))),
        )
        .unwrap_or(0.)
    };
    let early = slope(0., 0.35);
    let late = slope(8., Real::INFINITY);
    let diff = fit(&ms
        .iter()
        .copied()
        .filter(|(t, _)| t * s.gamma >= 6.)
        .collect::<Points>())
    .ok_or("no late window")?
    .0 / 2.;
    let decay = fit(&d.curves["correlation"]
        .iter()
        .filter(|(t, y)| *y > 0. && t * s.gamma <= 1.5)
        .map(|(t, y)| (*t, y.ln()))
        .collect::<Points>())
    .ok_or("no relaxation window")?
    .0;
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
    d.add("n", n as Real);
    d.add("steps", s.steps as Real);
    d.add("D_msd", diff);
    d.add("D_gk", integral);
    d.add("D_gk_short", peak);
    d.add("D_reference", s.temperature / s.gamma);
    d.add("tau", -1. / decay);
    d.add("early_power", early);
    d.add("late_power", late);
    d.add("h", h);
    d.add(
        "equipartition",
        d.curves["correlation"][0].1 / s.temperature,
    );
    Ok(d)
}
