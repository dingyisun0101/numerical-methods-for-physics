use staged_math::random::RandomReal;
/// Observations and forces must use the same truncated pair law. The
/// displacement supplied by CartesianSpace points from i towards j.
struct Fluid {
    space: CoordinateSpace<3, Real>,
    scratch: PairBuffer<Real>,
    forces: Vec<[Real; 3]>,
    potential: Real,
    virial: Real,
    cutoff: Real,
}

/// Potential and outward radial force in reduced units.
fn pair(r: Real) -> (Real, Real) {
    let inv6 = r.recip().powi(6);
    (4. * inv6 * (inv6 - 1.), 24. * inv6 * (2. * inv6 - 1.) / r)
}
impl Fluid {
    fn velocity_verlet(
        &mut self,
        position: &mut [[Real; 3]],
        velocity: &mut [[Real; 3]],
        dt: Real,
    ) -> Result<()> {
        kick(velocity, &self.forces, dt / 2.)?;
        drift(position, velocity, dt)?;
        self.evaluate(position)?;
        kick(velocity, &self.forces, dt / 2.)?;
        Ok(())
    }

    fn evaluate(&mut self, x: &[[Real; 3]]) -> Result<()> {
        let (uc, fc) = pair(self.cutoff);
        let totals = staged_physics::radial_sum(
            &self.space,
            x,
            self.cutoff,
            &mut self.scratch,
            &mut self.forces,
            |r| {
                let (u, f) = pair(r);
                Ok((u - uc + (r - self.cutoff) * fc, f - fc))
            },
        )?;
        self.potential = totals.potential;
        self.virial = totals.virial;
        Ok(())
    }
}

fn kinetic(v: &[[Real; 3]]) -> Real {
    v.iter().flatten().map(|x| x * x).sum::<Real>() / 2.
}
fn rescale(v: &mut [[Real; 3]], t: Real) {
    let factor = (1.5 * (v.len() - 1) as Real * t / kinetic(v)).sqrt();
    for a in v.iter_mut().flatten() {
        *a *= factor;
    }
}
/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    seed: u64,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let n = s.cells.pow(3);
    let side = (n as Real / s.density).cbrt();
    let space = CoordinateSpace::periodic([side; 3])?;
    let random = rng(seed);
    let mut position: Vec<[Real; 3]> = (0..n)
        .map(|i| {
            [1, s.cells, s.cells.pow(2)]
                .map(|stride| ((i / stride % s.cells) as Real + 0.5) * side / s.cells as Real)
        })
        .collect();
    let mut velocity: Vec<[Real; 3]> = (0..n)
        .map(|i| [0, 1, 2].map(|j| Real::normal(random.at(0, 6).event(i as u64, j))))
        .collect();
    for k in 0..3 {
        let cm = velocity.iter().map(|v| v[k]).sum::<Real>() / n as Real;
        for u in &mut velocity {
            u[k] -= cm;
        }
    }
    rescale(&mut velocity, s.temperature);
    let mut fluid = Fluid {
        space,
        scratch: PairBuffer::new(n)?,
        forces: vec![[0.; 3]; n],
        potential: 0.,
        virial: 0.,
        cutoff: s.cutoff,
    };
    fluid.evaluate(&position)?;
    let mut d = Data::default();
    let mut energies = vec![];
    let mut pressures = vec![];
    let mut temps = vec![];
    let mut snapshots = vec![];
    let bins = 48;
    let dr = side / 2. / bins as Real;
    let mut hist = vec![0.; bins];
    let mut structure = [0.; 12];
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
        snapshots.push((position.clone(), velocity.clone()));
        for hit in space
            .neighbors(&position, side * 0.5 * (1. - Real::EPSILON.max(1e-12)))?
            .indexed_pairs(PairMode::Unordered, &mut fluid.scratch)?
        {
            if let Some(bin) = hist.get_mut((hit.distance / dr) as usize) {
                *bin += 1.;
            }
        }
        for (m, shell) in structure.iter_mut().enumerate() {
            let q = TAU * (m + 1) as Real / side;
            for k in 0..3 {
                let z: Complex = position.iter().map(|p| phase(q * p[k])).sum();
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
    let mut rdf = vec![];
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
            2. * hist[..=i].iter().sum::<Real>() / (n * frames) as Real,
        );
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
            let (a, b) = &snapshots[start];
            let (c, d) = &snapshots[start + lag];
            origins += 1;
            for i in 0..n {
                for k in 0..3 {
                    msd += (c[i][k] - a[i][k]).powi(2);
                    vac += b[i][k] * d[i][k];
                }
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
    let long = fit(&ms[ms.len() / 2..]).ok_or("no MSD fit")?.0 / 6.;
    let earlier = fit(&ms[ms.len() / 3..]).ok_or("no MSD fit")?.0 / 6.;
    let exponent = power(ms[ms.len() / 2..].iter().copied()).ok_or("no MSD exponent")?;
    let drift = energies
        .iter()
        .map(|e| (e - energies[0]).abs())
        .fold(0., Real::max);
    let momentum = (0..3)
        .map(|k| velocity.iter().map(|p| p[k]).sum::<Real>().powi(2))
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
        ("steps", s.steps as Real),
        ("density", s.density),
        ("N", n as Real),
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
        let mut fluid = Fluid {
            space: CoordinateSpace::periodic([8.; 3])?,
            scratch: PairBuffer::new(2)?,
            forces: vec![[0.; 3]; 2],
            potential: 0.,
            virial: 0.,
            cutoff: 2.5,
        };
        let mut evaluate = |x: Real| -> Result<_> {
            fluid.evaluate(&[[0.; 3], [x, 0., 0.]])?;
            let [f, g] = [fluid.forces[0], fluid.forces[1]];
            assert_eq!(f, g.map(|component| -component));
            assert_eq!([f[1], f[2]], [0.; 2]);
            Ok((fluid.potential, f[0], fluid.virial))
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
