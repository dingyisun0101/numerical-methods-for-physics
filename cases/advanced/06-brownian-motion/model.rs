//! Separate equilibrium and cold-start Langevin ensembles. Unit mass and Boltzmann constant.
use crate::common::*;
use staged_physics::prelude::{
    Axis, LangevinThermostat, Particles, Scalar, UpdatePlan, constant, zeros,
};
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    n: usize,
    steps: usize,
    step: f64,
    gamma: f64,
    temperature: f64,
    replica: usize,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            self.n >= 128
                && self.gamma > 0.
                && self.temperature > 0.
                && self.step > 0.
                && self.step * self.gamma <= 0.1
                && self.steps as f64 * self.gamma * self.step >= 10.,
            "insufficient transport window",
        )
    }
}
pub fn solve(s: &Settings, seed: u64, ctx: &ExecutionContext) -> Result<Data> {
    let n = s.n;
    let h = s.step;
    let random = rng(seed)?;
    let mut p = Particles::declare(Axis::with_length(n * 2)?, Axis::with_length(1)?)?
        .with_representation::<f64>()?;
    let mut v: Vec<_> = (0..n)
        .map(|i| s.temperature.sqrt() * random.standard_normal_as::<f64>(0, 1, i as u64, 0))
        .collect();
    let initial = v.clone();
    v.resize(2 * n, 0.);
    p.positions_mut().with_initializer(zeros())?;
    p.accelerations_mut().with_initializer(zeros())?;
    p.velocities_mut().with_initializer(v.clone())?;
    p.alive_mut().with_initializer(constant(true))?;
    p.rigid_mut().with_initializer(constant(false))?;
    p.inverse_masses_mut().with_initializer(constant(1.0_f64))?;
    let mut bath = LangevinThermostat::declare(random, 2)?;
    bath.friction_mut().with_initializer(s.gamma)?;
    bath.thermal_energy_mut().with_initializer(s.temperature)?;
    bath.counter_mut().with_initializer(0_u64)?;
    let mut step = Scalar::declare()?;
    step.with_initializer(h)?;
    let mut run = UpdatePlan::ordered((bath.thermalize(&mut p, &step)?,))
        .prepare(ctx)?
        .instantiate()?;
    let mut x = vec![0.; n];
    let mut d = Data::default();
    let mut integral = 0.;
    let mut last = 0.;
    let mut peak = 0.;
    for t in 0..=s.steps {
        if t > 0 {
            run.execute()?;
            let obs = run.observe(p.velocities())?;
            let next = obs.native_values::<f64>()?;
            for i in 0..n {
                x[i] += h * (v[i] + next[i]) / 2.;
            }
            v.copy_from_slice(next);
        }
        let time = t as f64 * h;
        let corr = initial.iter().zip(&v).map(|(a, b)| a * b).sum::<f64>() / n as f64;
        let msd = x.iter().map(|x| x * x).sum::<f64>() / n as f64;
        let cold = v[n..].iter().map(|v| v * v).sum::<f64>() / n as f64;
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
    let slope = |lo: f64, hi: f64| {
        power(
            ms.iter()
                .copied()
                .filter(|(t, _)| (lo..=hi).contains(&(t * s.gamma))),
        )
        .unwrap_or(0.)
    };
    let early = slope(0., 0.35);
    let late = slope(8., f64::INFINITY);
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
            hist[k as usize] += 4. / n as f64;
        }
    }
    for (k, &p) in hist.iter().enumerate() {
        d.point("standardized histogram", (k as f64 + 0.5) / 4. - 4., p);
    }
    d.add("gamma", s.gamma);
    d.add("temperature", s.temperature);
    d.add("n", n as f64);
    d.add("steps", s.steps as f64);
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
/// A later fit window checks sensitivity to the ballistic transient.
pub fn late_diffusion(data: &Data) -> Result<f64> {
    let gamma = *data.values.get("gamma").ok_or("missing friction")?;
    let points: Points = data
        .curves
        .get("MSD")
        .ok_or("missing displacements")?
        .iter()
        .copied()
        .filter(|(t, _)| t * gamma >= 8.)
        .collect();
    Ok(fit(&points).ok_or("insufficient late displacements")?.0 / 2.)
}

/// Reintegrate the stored correlation with a shorter cutoff, using recorded times.
pub fn short_diffusion(data: &Data) -> Result<f64> {
    let gamma = *data.values.get("gamma").ok_or("missing friction")?;
    let points = data
        .curves
        .get("correlation")
        .ok_or("missing correlation")?;
    require(
        points.first().is_some_and(|p| p.0 == 0.)
            && points.last().is_some_and(|p| p.0 * gamma >= 3.),
        "incomplete correlation window",
    )?;
    let mut integral = 0.;
    for pair in points.windows(2).take_while(|p| p[1].0 * gamma <= 3.) {
        let [(t0, c0), (t1, c1)] = [pair[0], pair[1]];
        require(t1 > t0, "non-increasing time")?;
        integral += (t1 - t0) * (c0 + c1) / 2.;
    }
    Ok(integral)
}

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let values: Vec<_> = rows.iter().map(|r| r["D_msd"] / r["D_reference"]).collect();
    let avg = mean(&values);
    Ok((
        json!({"replicates":replicates(rows,&["gamma","temperature","n","steps","h"],&["D_msd","D_gk","tau"]),"mean_D_ratio":avg,"relaxation_time":r["tau"],"early":r["early_power"],"late":r["late_power"]}),
        [
            (
                "Displacement",
                "Time",
                "Mean square",
                vec![
                    ("Ensemble".into(), r.curves["MSD"].clone()),
                    ("Continuum".into(), r.curves["continuum MSD"].clone()),
                ],
            ),
            (
                "Thermalization",
                "Time",
                "Velocity second moment",
                vec![
                    ("Cold start".into(), r.curves["from rest"].clone()),
                    ("Prediction".into(), r.curves["thermal prediction"].clone()),
                ],
            ),
        ],
    ))
}
