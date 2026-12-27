use staged_math::random::{Draws, Normal, Purpose};
use staged_physics::BathStep;

#[derive(Clone)]
struct Ensemble {
    position: Vector<Real>,
    thermal: Vector<Real>,
    cold: Vector<Real>,
}

struct Sample {
    corr: Real,
    msd: Real,
    cold: Real,
}

impl Ensemble {
    fn sample(&self, initial: &Vector<Real>) -> Result<Sample> {
        let n = Natural::count(initial.len()).exact::<Real>()?;
        Ok(Sample {
            corr: initial.dot(&self.thermal)? / n,
            msd: self.position.norm_squared() / n,
            cold: self.cold.norm_squared() / n,
        })
    }

    fn evolve(
        &self,
        next: &mut Self,
        bath: BathStep<Real>,
        step: Real,
        draws: Draws,
    ) -> Result<()> {
        let (equilibrium, from_rest) = draws.split(self.position.axis())?;
        bath.propose(&self.thermal, &mut next.thermal, equilibrium)?;
        bath.propose(&self.cold, &mut next.cold, from_rest)?;
        for i in self.position.axis().indices() {
            next.position[i] = self.position[i] + step * (self.thermal[i] + next.thermal[i]) / 2.;
        }
        Ok(())
    }
}

/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    fields: Fields,
    seed: u64,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let n = s.n;
    let h = s.step;
    let random = rng(seed);
    let bath = LangevinBath::new(FrictionRate(s.gamma), ThermalEnergy(s.temperature))?
        .velocity_step(Mass(1.), TimeStep(h))?;
    let particles = Axis::named("particle", n)?;
    let draw = random.draws(Purpose::fixed("thermal equilibrium", 1), 0);
    let initial = Normal::new(0., s.temperature.sqrt())?.sample(&particles, draw);
    let mut state = fields.state(Ensemble {
        position: particles.vector(|_| 0.),
        thermal: initial.clone(),
        cold: particles.vector(|_| 0.),
    });
    let mut d = Data::default();
    let mut integral = 0.;
    let mut last = 0.;
    let mut peak = 0.;
    for t in 0..=s.steps {
        if t > 0 && t.is_multiple_of(16) {
            progress().await;
        }
        if t > 0 {
            let draws = random.draws(Purpose::fixed("Langevin bath", 2), t - 1);
            state.advance(|old, next| old.evolve(next, bath, h, draws))?;
        }
        let time = t as Real * h;
        let Sample { corr, msd, cold } = state.current().sample(&initial)?;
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
    let mut hist = Axis::named("standardized speed bin", 32)?.vector(|_| 0.);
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
