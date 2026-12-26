//! Separate equilibrium and cold-start Langevin ensembles. Unit mass and Boltzmann constant.
use crate::common::*;
use staged_physics::{FrictionRate, LangevinBath, Mass, ThermalEnergy, TimeStep};
inputs! {
    n: usize,
    steps: usize,
    step: Real,
    gamma: Real,
    temperature: Real,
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
                && self.steps as Input * self.gamma * self.step >= 10.,
            "insufficient transport window",
        )
    }
}

// The same algorithm is compiled for each representation supported by the suite.
real_module! {
    mod simulation {
        use super::super::*;
        type Points = crate::common::Points<Real>;
        type Data = crate::common::Measurements<Real>;
        include!("algorithm.rs");
    }
}

/// Prepare the study once, then export completed diagnostics for analysis.
pub async fn solve(
    s: &Settings,
    seed: u64,
    ctx: &dyn Executor,
    progress: impl AsyncFnMut(),
) -> Result<Data> {
    specialize!(ctx.manifest(), simulation, |fields, model| {
        let parameters = s.resolve()?;
        model::solve(fields, &parameters, seed, ctx, progress)
            .await?
            .export()
    })
}

/// A later fit window checks sensitivity to the ballistic transient.
pub fn late_diffusion(data: &Data) -> Result<Input> {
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
pub fn short_diffusion(data: &Data) -> Result<Input> {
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
