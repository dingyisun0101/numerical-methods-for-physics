//! Force-shifted periodic fluid, velocity Verlet and multiple transport origins.
use crate::common::*;
use staged_math::{CartesianSpace, PairMode, PairWorkspace};
use staged_physics::splitting::{drift, kick};

/// Observations and forces must use the same truncated pair law. The
/// displacement supplied by CartesianSpace points from i towards j.
struct Fluid {
    space: CartesianSpace<3>,
    scratch: PairWorkspace,
    forces: Vec<[f64; 3]>,
    potential: f64,
    virial: f64,
    cutoff: f64,
}

/// Potential and outward radial force in reduced units.
fn pair(r: f64) -> (f64, f64) {
    let inv6 = r.recip().powi(6);
    (4. * inv6 * (inv6 - 1.), 24. * inv6 * (2. * inv6 - 1.) / r)
}
impl Fluid {
    fn evaluate(&mut self, x: &[[f64; 3]]) -> Result<()> {
        let (uc, fc) = pair(self.cutoff);
        self.forces.fill([0.; 3]);
        self.potential = 0.;
        self.virial = 0.;
        for hit in self
            .space
            .neighbors(x, self.cutoff)?
            .indexed_pairs(PairMode::Unordered, &mut self.scratch)?
        {
            let [i, j] = hit.pair.endpoints();
            let r = hit.distance;
            require(r > 0., "coincident fluid particles")?;
            let (u, f) = pair(r);
            let radial = f - fc;
            self.potential += u - uc + (r - self.cutoff) * fc;
            self.virial += r * radial;
            for (k, d) in hit.displacement.into_iter().enumerate() {
                let component = radial * d / r;
                self.forces[i][k] -= component;
                self.forces[j][k] += component;
            }
        }
        Ok(())
    }
}
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    cells: usize,
    density: f64,
    temperature: f64,
    cutoff: f64,
    step: f64,
    warmup: usize,
    steps: usize,
    replica: usize,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            (3..=16).contains(&self.cells)
                && self.density > 0.
                && self.temperature > 0.
                && self.step > 0.
                && self.steps >= 200
                && self.cutoff > 0.
                && self.cutoff < self.cells as f64 / self.density.cbrt() / 2.,
            "invalid periodic fluid",
        )
    }
}
fn kinetic(v: &[[f64; 3]]) -> f64 {
    v.iter().flatten().map(|x| x * x).sum::<f64>() / 2.
}
fn rescale(v: &mut [[f64; 3]], t: f64) {
    let factor = (1.5 * (v.len() - 1) as f64 * t / kinetic(v)).sqrt();
    for a in v.iter_mut().flatten() {
        *a *= factor;
    }
}
/// Compute one result, yielding between complete numerical blocks.
pub async fn solve(s: &Settings, seed: u64, _: &dyn Executor) -> Result<Data> {
    let n = s.cells.pow(3);
    let side = (n as f64 / s.density).cbrt();
    let space = CartesianSpace::periodic([side; 3])?;
    let random = rng(seed);
    let mut x: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            [1, s.cells, s.cells.pow(2)]
                .map(|stride| ((i / stride % s.cells) as f64 + 0.5) * side / s.cells as f64)
        })
        .collect();
    let mut v: Vec<[f64; 3]> = (0..n)
        .map(|i| [0, 1, 2].map(|j| random.at(0, 6).event(i as u64, j).standard_normal_f64()))
        .collect();
    for k in 0..3 {
        let cm = v.iter().map(|v| v[k]).sum::<f64>() / n as f64;
        for u in &mut v {
            u[k] -= cm;
        }
    }
    rescale(&mut v, s.temperature);
    let mut forces = Fluid {
        space,
        scratch: PairWorkspace::new(n)?,
        forces: vec![[0.; 3]; n],
        potential: 0.,
        virial: 0.,
        cutoff: s.cutoff,
    };
    forces.evaluate(&x)?;
    let mut d = Data::default();
    let mut energies = vec![];
    let mut pressures = vec![];
    let mut temps = vec![];
    let mut snapshots = vec![];
    let bins = 48;
    let dr = side / 2. / bins as f64;
    let mut hist = vec![0.; bins];
    let mut structure = [0.; 12];
    let dt = s.step;
    for i in 0..=s.warmup + s.steps {
        if i > 0 && i.is_multiple_of(64) {
            crate::execution::boundary().await;
        }
        if i > 0 {
            kick(&mut v, &forces.forces, dt / 2.)?;
            drift(&mut x, &v, dt)?;
            forces.evaluate(&x)?;
            kick(&mut v, &forces.forces, dt / 2.)?;
        }
        if i < s.warmup {
            if i % 20 == 0 {
                rescale(&mut v, s.temperature);
            }
            continue;
        }
        let j = i - s.warmup;
        if !j.is_multiple_of(5) {
            continue;
        }
        let time = j as f64 * dt;
        let k = kinetic(&v);
        let total = (k + forces.potential) / n as f64;
        let temp = 2. * k / (3. * (n - 1) as f64);
        let p = (2. * k + forces.virial) / (3. * side.powi(3));
        energies.push(total);
        pressures.push(p);
        temps.push(temp);
        d.point("energy", time, total);
        d.point("temperature", time, temp);
        d.point("pressure", time, p);
        snapshots.push((x.clone(), v.clone()));
        for hit in space
            .neighbors(&x, side * 0.5 * (1. - 1e-12))?
            .indexed_pairs(PairMode::Unordered, &mut forces.scratch)?
        {
            hist[(hit.distance / dr) as usize] += 1.;
        }
        for (m, shell) in structure.iter_mut().enumerate() {
            let q = TAU * (m + 1) as f64 / side;
            for k in 0..3 {
                let z: Complex = x.iter().map(|p| phase(q * p[k])).sum();
                *shell += z.norm_sqr() / (3 * n) as f64;
            }
        }
    }
    let frames = snapshots.len();
    for (m, val) in structure.iter().enumerate() {
        d.point(
            "structure",
            TAU * (m + 1) as f64 / side,
            val / frames as f64,
        );
    }
    let mut rdf = vec![];
    for (i, count) in hist.iter().enumerate() {
        let r = dr * i as f64;
        let volume = 4. * PI * ((r + dr).powi(3) - r.powi(3)) / 3.;
        let g = count * 2. * side.powi(3) / ((n * (n - 1) * frames) as f64 * volume);
        d.point("radial distribution", r + dr / 2., g);
        rdf.push(g);
    }
    let minimum = (1..bins - 1)
        .find(|&i| dr * i as f64 > 1.25 && rdf[i] < rdf[i - 1] && rdf[i] <= rdf[i + 1]);
    if let Some(i) = minimum {
        d.add("first_minimum", dr * (i + 1) as f64);
        d.add(
            "coordination",
            2. * hist[..=i].iter().sum::<f64>() / (n * frames) as f64,
        );
    }
    let mut integral = 0.;
    let mut last = 0.;
    let mut short = 0.;
    for lag in 0..=frames / 2 {
        if lag > 0 && lag.is_multiple_of(32) {
            crate::execution::boundary().await;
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
        let time = lag as f64 * dt * 5.;
        msd /= (origins * n) as f64;
        vac /= (origins * n) as f64;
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
        .fold(0., f64::max);
    let momentum = (0..3)
        .map(|k| v.iter().map(|p| p[k]).sum::<f64>().powi(2))
        .sum::<f64>()
        .sqrt();
    require(momentum < 1e-8 && drift < 0.1, "fluid conservation failure")?;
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
        ("steps", s.steps as f64),
        ("density", s.density),
        ("N", n as f64),
    ] {
        d.add(k, v);
    }
    Ok(d)
}
pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    Ok((
        json!({"replicates":replicates(rows,&["density","target_temperature","N","step","cutoff","steps"],&["pressure","kinetic_temperature","D_msd","D_gk","late_power"]),"interpretation":"finite-window estimates"}),
        [
            trace(r, "radial distribution", "Distance", "g(r)"),
            trace(r, "MSD", "Lag", "Mean squared displacement"),
        ],
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn periodic_force_energy_and_virial_share_the_shifted_law() -> Result<()> {
        let mut fluid = Fluid {
            space: CartesianSpace::periodic([8.; 3])?,
            scratch: PairWorkspace::new(2)?,
            forces: vec![[0.; 3]; 2],
            potential: 0.,
            virial: 0.,
            cutoff: 2.5,
        };
        let mut evaluate = |x: f64| -> Result<_> {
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
            let h = 1e-6;
            let derivative = (evaluate(r + h)?.0 - evaluate(r - h)?.0) / (2. * h);
            assert!((derivative - force).abs() < 1e-7);
            assert!((virial + r * force).abs() < 1e-12);
        }
        let (u, f, _) = evaluate(2.5 - 1e-7)?;
        assert!(u.abs() < 1e-14 && f.abs() < 2e-8);
        assert_eq!(evaluate(2.5)?, (0., 0., 0.));
        assert_eq!(evaluate(2.51)?, (0., 0., 0.));
        assert!(evaluate(8.).is_err());
        Ok(())
    }
}
