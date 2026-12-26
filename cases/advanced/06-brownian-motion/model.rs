//! Separate equilibrium and cold-start Langevin ensembles. Unit mass and Boltzmann constant.
use crate::common::*;
use staged_physics::{FrictionRate, LangevinBath, Mass, ThermalEnergy, TimeStep};
#[derive(Clone, Serialize, Deserialize)]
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
/// Compute one result, yielding between complete numerical blocks.
pub async fn solve(s: &Settings, seed: u64, _: &dyn Executor) -> Result<Data> {
    let n = s.n;
    let h = s.step;
    let random = rng(seed);
    let bath = LangevinBath::new(FrictionRate(s.gamma), ThermalEnergy(s.temperature))?
        .velocity_step(Mass(1.), TimeStep(h))?;
    let mut v: Vec<_> = (0..n)
        .map(|i| s.temperature.sqrt() * random.at(0, 1).event(i as u64, 0).standard_normal_f64())
        .collect();
    let initial = v.clone();
    v.resize(2 * n, 0.);
    let mut x = vec![0.; n];
    let mut d = Data::default();
    let mut integral = 0.;
    let mut last = 0.;
    let mut peak = 0.;
    for t in 0..=s.steps {
        if t > 0 && t.is_multiple_of(16) {
            crate::execution::boundary().await;
        }
        if t > 0 {
            let draws = random.at((t - 1) as u64, 2);
            for (i, vel) in v.iter_mut().enumerate() {
                let next = bath.apply(*vel, draws.event(i as u64, 0).standard_normal_f64())?;
                if i < n {
                    x[i] += h * (*vel + next) / 2.;
                }
                *vel = next;
            }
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
