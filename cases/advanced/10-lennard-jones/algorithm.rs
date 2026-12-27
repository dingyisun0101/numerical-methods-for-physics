use staged_math::random::{Normal, Purpose};

struct Fluid {
    space: PeriodicCell<3, Real>,
    forces: Matrix<Real>,
    potential: Real,
    virial: Real,
    cutoff: Real,
}

/// Potential and outward radial force in reduced units.
fn pair(r: Real) -> PairValue<Real> {
    let inv6 = r.recip().powi(6);
    PairValue {
        potential: 4. * inv6 * (inv6 - 1.),
        force: OutwardForce(24. * inv6 * (2. * inv6 - 1.) / r),
    }
}
impl Fluid {
    fn velocity_verlet(
        &mut self,
        position: &mut Matrix<Real>,
        velocity: &mut Matrix<Real>,
        dt: Real,
    ) -> Result<()> {
        let half = TimeStep(dt / 2.);
        self.space.kick(velocity, &self.forces, Mass(1.), half)?;
        self.space.drift(position, velocity, TimeStep(dt))?;
        self.evaluate(position)?;
        self.space.kick(velocity, &self.forces, Mass(1.), half)?;
        Ok(())
    }

    fn evaluate(&mut self, x: &Matrix<Real>) -> Result<()> {
        let cutoff = self.cutoff;
        let edge = pair(cutoff);
        let totals = self.space.evaluate(x, cutoff, &mut self.forces, |r| {
            pair(r).force_shifted(r, cutoff, edge)
        })?;
        self.potential = totals.potential;
        self.virial = totals.virial;
        Ok(())
    }
}

fn kinetic(v: &Matrix<Real>) -> Real {
    v.iter().map(|x| x * x).sum::<Real>() / 2.
}
fn rescale(v: &mut Matrix<Real>, t: Real) {
    let factor = (1.5 * (v.rows().length() - 1) as Real * t / kinetic(v)).sqrt();
    for a in v.iter_mut() {
        *a *= factor;
    }
}
struct Snapshot {
    position: Matrix<Real>,
    velocity: Matrix<Real>,
}
/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    seed: u64,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let n = s.cells.pow(3);
    let side = (n as Real / s.density).cbrt();
    require(
        s.cutoff < side / 2.,
        "cutoff reaches the periodic image at this precision",
    )?;
    let particles = Axis::named("particle", n)?;
    let axes = Axis::named("Cartesian component", 3)?;
    let space = PeriodicCell::new(&particles, &axes.vector(|_| side))?;
    let mut position = particles.matrix(&axes, |i, k| {
        let stride = s.cells.pow(k as u32);
        ((i / stride % s.cells) as Real + 0.5) * side / s.cells as Real
    })?;
    let draws = rng(seed).draws(Purpose::fixed("initial velocities", 6), 0);
    let mut velocity = Normal::<Real>::standard().components(&particles, &axes, draws)?;
    for k in axes.indices() {
        let cm = velocity.column(k).copied().sum::<Real>() / n as Real;
        for i in particles.indices() {
            velocity[(i, k)] -= cm;
        }
    }
    rescale(&mut velocity, s.temperature);
    let mut fluid = Fluid {
        space,
        forces: position.map(|_| 0.),
        potential: 0.,
        virial: 0.,
        cutoff: s.cutoff,
    };
    fluid.evaluate(&position)?;
    let mut d = Data::default();
    let mut energies = Samples::new();
    let mut pressures = Samples::new();
    let mut temps = Samples::new();
    let mut snapshots = Samples::new();
    let bins = 48;
    let dr = side / 2. / bins as Real;
    let mut hist = Axis::named("radial shell", bins)?.vector(|_| 0.);
    let mut structure = Axis::named("wave number", 12)?.vector(|_| 0.);
    let dt = s.step;
    // Rescaling is confined to equilibration. The last warmup step
    // produces the initial state of the microcanonical trajectory.
    for i in 0..s.warmup {
        if i.is_multiple_of(20) {
            rescale(&mut velocity, s.temperature);
        }
        if (i + 1).is_multiple_of(64) {
            progress().await;
        }
        fluid.velocity_verlet(&mut position, &mut velocity, dt)?;
    }
    for j in 0..=s.steps {
        if j > 0 {
            if (s.warmup + j).is_multiple_of(64) {
                progress().await;
            }
            fluid.velocity_verlet(&mut position, &mut velocity, dt)?;
        }
        if !j.is_multiple_of(5) {
            continue;
        }
        let time = j as Real * dt;
        let k = kinetic(&velocity);
        let total = (k + fluid.potential) / n as Real;
        let temp = 2. * k / (3. * (n - 1) as Real);
        let p = (2. * k + fluid.virial) / (3. * side.powi(3));
        energies.push(total);
        pressures.push(p);
        temps.push(temp);
        d.point("energy", time, total);
        d.point("temperature", time, temp);
        d.point("pressure", time, p);
        snapshots.push(Snapshot {
            position: position.clone(),
            velocity: velocity.clone(),
        });
        fluid.space.distances(
            &position,
            side * 0.5 * (1. - Real::EPSILON.max(1e-12)),
            |r| {
                if let Some(bin) = hist.get_mut((r / dr) as usize) {
                    *bin += 1.;
                }
            },
        )?;
        for (m, shell) in structure.iter_mut().enumerate() {
            let q = TAU * (m + 1) as Real / side;
            for k in axes.indices() {
                let z: Complex = position.column(k).map(|&x| phase(q * x)).sum();
                *shell += z.norm_sqr() / (3 * n) as Real;
            }
        }
    }
    let frames = snapshots.len();
    for (m, val) in structure.iter().enumerate() {
        d.point(
            "structure",
            TAU * (m + 1) as Real / side,
            val / frames as Real,
        );
    }
    let mut rdf = Samples::new();
    for (i, count) in hist.iter().enumerate() {
        let r = dr * i as Real;
        let volume = 4. * PI * ((r + dr).powi(3) - r.powi(3)) / 3.;
        let g = count * 2. * side.powi(3) / ((n * (n - 1) * frames) as Real * volume);
        d.point("radial distribution", r + dr / 2., g);
        rdf.push(g);
    }
    let minimum = (1..bins - 1)
        .find(|&i| dr * i as Real > 1.25 && rdf[i] < rdf[i - 1] && rdf[i] <= rdf[i + 1]);
    if let Some(i) = minimum {
        d.add("first_minimum", dr * (i + 1) as Real);
        d.add(
            "coordination",
            2. * hist.iter().take(i + 1).sum::<Real>() / (n * frames) as Real,
        );
    }
    if minimum.is_none() {
        d.missing("coordination", "no resolved first radial minimum");
    }
    let mut integral = 0.;
    let mut last = 0.;
    let mut short = 0.;
    for lag in 0..=frames / 2 {
        if lag > 0 && lag.is_multiple_of(32) {
            progress().await;
        }
        let (mut msd, mut vac, mut origins) = (0., 0., 0);
        for start in (0..frames - lag).step_by(3) {
            let first = &snapshots[start];
            let last = &snapshots[start + lag];
            origins += 1;
            for (x, y) in last.position.paired(&first.position)? {
                msd += (x - y).powi(2);
            }
            for (u, v) in first.velocity.paired(&last.velocity)? {
                vac += u * v;
            }
        }
        let time = lag as Real * dt * 5.;
        msd /= (origins * n) as Real;
        vac /= (origins * n) as Real;
        if lag > 0 {
            integral += dt * 5. * (vac + last) / 6.;
        }
        if lag == frames / 4 {
            short = integral;
        }
        d.point("MSD", time, msd);
        d.point("VACF", time, vac);
        last = vac;
    }
    let ms = &d.curves["MSD"];
    let long = fit(&ms[ms.len() / 2..]).ok_or("no MSD fit")?.slope / 6.;
    let earlier = fit(&ms[ms.len() / 3..]).ok_or("no MSD fit")?.slope / 6.;
    let exponent = power(ms[ms.len() / 2..].iter().copied()).ok_or("no MSD exponent")?;
    let drift = energies
        .iter()
        .map(|e| (e - energies[0]).abs())
        .fold(0., Real::max);
    let momentum = axes
        .indices()
        .map(|k| velocity.column(k).copied().sum::<Real>().powi(2))
        .sum::<Real>()
        .sqrt();
    let momentum_limit =
        (32. * Real::EPSILON * ((n * (s.steps + s.warmup)) as Real * s.temperature).sqrt())
            .max(1e-8);
    d.add("momentum_limit", momentum_limit);
    require(
        momentum < momentum_limit && drift < 0.1,
        "fluid conservation failure",
    )?;
    d.count("steps", s.steps);
    d.count("N", n);
    d.count("replica", s.replica);
    for (k, v) in [
        ("D_msd", long),
        ("D_gk", integral),
        ("D_msd_earlier", earlier),
        ("D_gk_short", short),
        ("late_power", exponent),
        ("kinetic_temperature", mean(&temps)),
        (
            "temperature_shift",
            mean(&temps[frames / 2..]) - mean(&temps[..frames / 2]),
        ),
        ("pressure", mean(&pressures)),
        ("energy_max_drift_per_particle", drift),
        ("momentum", momentum),
        ("target_temperature", s.temperature),
        ("step", s.step),
        ("cutoff", s.cutoff),
        ("density", s.density),
    ] {
        d.add(k, v);
    }
    Ok(d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn periodic_force_energy_and_virial_share_the_shifted_law() -> Result<()> {
        let particles = Axis::named("particle", 2)?;
        let axes = Axis::named("Cartesian component", 3)?;
        let mut fluid = Fluid {
            space: PeriodicCell::new(&particles, &axes.vector(|_| 8.))?,
            forces: particles.matrix(&axes, |_, _| 0.)?,
            potential: 0.,
            virial: 0.,
            cutoff: 2.5,
        };
        let mut evaluate = |x: Real| -> Result<_> {
            fluid.evaluate(
                &particles.matrix(&axes, |i, k| if i == 1 && k == 0 { x } else { 0. })?,
            )?;
            for k in axes.indices() {
                assert_eq!(fluid.forces[(0, k)], -fluid.forces[(1, k)]);
                if k > 0 {
                    assert_eq!(fluid.forces[(0, k)], 0.);
                }
            }
            Ok((fluid.potential, fluid.forces[(0, 0)], fluid.virial))
        };
        // The force on particle zero is dU/dr for this orientation.
        for r in [1.0, 1.25, 2.25] {
            let state = evaluate(r)?;
            assert_eq!(state, evaluate(r - 8.)?);
            let (_, force, virial) = state;
            let h = (Real::EPSILON.cbrt() / 8.).max(1e-6);
            let derivative = (evaluate(r + h)?.0 - evaluate(r - h)?.0) / (2. * h);
            assert!(
                (derivative - force).abs() < (3. * Real::EPSILON / h + 5000. * h * h).max(1e-7)
            );
            assert!(
                (virial + r * force).abs() < (4. * Real::EPSILON * (r * force).abs()).max(1e-12)
            );
        }
        let (u, f, _) = evaluate(2.5 - (4. * Real::EPSILON).max(1e-7))?;
        assert!(u.abs() < Real::EPSILON.max(1e-14) && f.abs() < Real::EPSILON.max(2e-8));
        assert_eq!(evaluate(2.5)?, (0., 0., 0.));
        assert_eq!(evaluate(2.51)?, (0., 0., 0.));
        assert!(evaluate(8.).is_err());
        Ok(())
    }
}
