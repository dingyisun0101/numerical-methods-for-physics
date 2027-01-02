use wishbone::prelude::Real as Domain;
use wishbone::{
    prelude::{Axis, I32, Matrix, NEW_OBJ, Property, U64, Values, Vector, scalar},
    random::{Draw, Excluded, Included, Items, Random, Uniform},
    storage::IntoStorage,
    types::ResultIn,
};
type Signed = i32;

struct Square {
    side: usize,
    neighbors: Vec<[usize; 4]>,
}
impl Square {
    fn periodic(n: usize) -> Self {
        let neighbors = (0..n * n)
            .map(|i| {
                let (x, y) = (i % n, i / n);
                [
                    y * n + (x + 1) % n,
                    ((y + 1) % n) * n + x,
                    y * n + (x + n - 1) % n,
                    ((y + n - 1) % n) * n + x,
                ]
            })
            .collect();
        Self { side: n, neighbors }
    }
    fn products(&self, spins: &[Signed], lags: usize) -> Result<Vec<Signed>> {
        let axis = Axis::new(self.side, None);
        let values = spins
            .iter()
            .map(|&z| scalar!(Domain, I32, z))
            .collect::<Vec<_>>();
        let matrix = Matrix::new(axis.clone(), axis, Values(values), Property::GENERAL)?;
        let output = (&matrix)
            .result_in(NEW_OBJ)
            .periodic_sign_products(lags)?
            .finish();
        Ok(output
            .into_tensor()
            .into_storage()
            .0
            .iter()
            .map(|z| z.native())
            .collect())
    }
}
fn sums(spins: &[Signed], adj: &Square) -> (Signed, Signed) {
    let bonds = spins
        .iter()
        .zip(&adj.neighbors)
        .map(|(z, nb)| z * (spins[nb[0]] + spins[nb[1]]))
        .sum();
    (bonds, spins.iter().sum())
}
// The zero-field energy change is one of -8, -4, 0, 4, 8.
// The field contribution depends on the spin sign, so there are ten rates.
struct Metropolis {
    probability: [[Real; 5]; 2],
}

impl Metropolis {
    fn new(temperature: Real, field: Real) -> Result<Self> {
        let probability = std::array::from_fn(|row| {
            std::array::from_fn(|column| {
                let spin = 2. * row as Real - 1.;
                let bond_change = 4. * (column as Real - 2.);
                let delta = bond_change + 2. * spin * field;
                (-delta / temperature).exp().min(1.)
            })
        });
        Ok(Self { probability })
    }
    fn accepts(&self, spin: Signed, bond_change: Signed, draw: Real) -> bool {
        let row = usize::from(spin > 0);
        let column = ((bond_change + 8) / 4) as usize;
        draw < self.probability[row][column]
    }
}

fn bond_energy_change(spins: &[Signed], adj: &Square, i: usize) -> Signed {
    2 * spins[i] * adj.neighbors[i].iter().map(|&j| spins[j]).sum::<Signed>()
}
struct Lattice {
    spins: Vec<Signed>,
    adj: Square,
    bonds: Signed,
    magnetization: Signed,
}
impl Lattice {
    /// Each proposal sees every previously accepted flip in this sweep.
    fn sweep(
        &mut self,
        metropolis: &Metropolis,
        proposals: &[usize],
        acceptance: &[Real],
    ) -> Result<usize> {
        let mut accepted = 0;
        for (&i, &draw) in proposals.iter().zip(acceptance) {
            let change = bond_energy_change(&self.spins, &self.adj, i);
            let spin = self.spins[i];
            if metropolis.accepts(spin, change, draw) {
                self.magnetization -= 2 * spin;
                self.bonds -= change;
                self.spins[i] *= -1;
                accepted += 1;
            }
        }
        Ok(accepted)
    }
}

/// Sufficient statistics for either enumeration or sampled configurations.
#[derive(Default)]
struct Moments {
    weight: Real,
    magnetization: Real,
    absolute: Real,
    second: Real,
    fourth: Real,
    energy: Real,
    energy_squared: Real,
    second_energy: Real,
    fourth_energy: Real,
}
impl Moments {
    fn accumulate(&mut self, observations: &mut Vec<[Real; 3]>, gpu: bool) -> Result<()> {
        let values: Vec<_> = observations.iter().flat_map(|&[m, e, _]| [m, e]).collect();
        for ([m, e, w], pair) in observations
            .drain(..)
            .zip(squares(&values, gpu)?.as_chunks::<2>().0)
        {
            self.add(m, e, w, pair[0], pair[1]);
        }
        Ok(())
    }
    fn add(&mut self, m: Real, e: Real, w: Real, z: Real, e2: Real) {
        self.weight += w;
        self.magnetization += w * m;
        self.absolute += w * m.abs();
        self.second += w * z;
        self.fourth += w * (z * z);
        self.energy += w * e;
        self.energy_squared += w * e2;
        self.second_energy += w * (z * e);
        self.fourth_energy += w * (z * z * e);
    }
    fn finish(&self, t: Real, n: Real, d: &mut Data) {
        let w = self.weight;
        let (m, a) = (self.magnetization / w, self.absolute / w);
        let (b, c) = (self.second / w, self.fourth / w);
        let (e, ee) = (self.energy / w, self.energy_squared / w);
        let (be, ce) = (self.second_energy / w, self.fourth_energy / w);
        let db = (be - b * e) / (t * t);
        let dc = (ce - c * e) / (t * t);
        for (name, value) in [
            ("signed_m", m),
            ("abs_m", a),
            ("energy", e / n),
            ("binder", 1. - c / (3. * b * b)),
            ("binder_derivative", (2. * c * db / b - dc) / (3. * b * b)),
            ("heat", (ee - e * e) / (n * t * t)),
            ("chi", n * (b - m * m) / t),
            ("chi_abs", n * (b - a * a) / t),
        ] {
            d.add(name, value);
        }
    }
}
#[test]
fn flip_table_includes_field_sign_and_rejects_threshold_equality() {
    let temperature = 2.0;
    let field = 0.5;
    let rule = Metropolis::new(temperature, field).unwrap();
    for spin in [-1, 1] {
        for change in [-8, -4, 0, 4, 8] {
            let delta = change as Real + 2. * field * spin as Real;
            let threshold = (-delta / temperature).exp().min(1.);
            assert!(rule.accepts(spin, change, threshold / 2.));
            assert!(!rule.accepts(spin, change, threshold));
        }
    }
}

#[test]
fn wishbone_correlations_match_direct_pairs() -> Result<()> {
    Execution::standalone(Precision::Double)?;
    for n in [4, 7, 24, 48, 63, 64, 65] {
        let adj = Square::periodic(n);
        let spins: Vec<_> = (0..n * n)
            .map(|i| if (i * i + 17 * i) % 37 < 15 { 1 } else { -1 })
            .collect();
        let sums = adj.products(&spins, n / 2 + 1)?;
        for (r, &actual) in sums.iter().enumerate() {
            let mut expected = 0;
            for y in 0..n {
                for x in 0..n {
                    expected += spins[y * n + x]
                        * (spins[y * n + (x + r) % n] + spins[(y + r) % n * n + x]);
                }
            }
            assert_eq!(actual, expected);
        }
    }
    Ok(())
}

/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    seed: u64,
    gpu: bool,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let (n, t, h) = (s.n, s.temperature, s.field);
    let count = n * n;
    let nf = count as Real;
    let adj = Square::periodic(n);
    let random = rng(seed)?;
    let draws = |domain: u64, step: usize| Draw::at(step as u64).coordinates(domain, Items(0, 1));
    let unit = |domain: u64, step: usize| -> Result<Vec<Real>> {
        Ok(samples::<Real>(Vector::new(
            Axis::new(count, None),
            Random(
                &random,
                draws(domain, step),
                Uniform(
                    Included((0. as Real).scalar()),
                    Excluded((1. as Real).scalar()),
                ),
            ),
        )?))
    };
    let mut spins = vec![1; count];
    if s.replica % 2 == 1 {
        for (spin, u) in spins.iter_mut().zip(unit(1, 0)?) {
            if u < 0.5 {
                *spin = -1;
            }
        }
    }
    let mut d = Data::default();
    let mut moments = Moments::default();
    let mut observations = Vec::with_capacity(OBSERVATION_BATCH);
    d.count("size", n);
    d.count("replica", s.replica);
    d.add("T", t);
    d.add("field", h);
    if s.exact {
        let mut levels = std::collections::BTreeSet::new();
        for mask in 0..65536 {
            if mask > 0 && mask % 4096 == 0 {
                progress().await;
            }
            for (i, z) in spins.iter_mut().enumerate() {
                *z = 2 * ((mask >> i) & 1) - 1;
            }
            let (b, m) = sums(&spins, &adj);
            // Check a representative of every zero-field level during enumeration.
            if h == 0. && levels.insert(-b) {
                require(
                    adj.products(&spins, 2)?[1] == b,
                    "Wishbone Ising energy mismatch",
                )?;
            }
            let e = -(b as Real) - h * m as Real;
            for i in 0..count {
                let de = bond_energy_change(&spins, &adj, i);
                spins[i] *= -1;
                let (after, next) = sums(&spins, &adj);
                spins[i] *= -1;
                require(
                    b - after == de && next == m - 2 * spins[i],
                    "local energy disagreement",
                )?;
            }
            observations.push([m as Real / nf, e, ((-(2. + h.abs()) * nf - e) / t).exp()]);
            if observations.len() == OBSERVATION_BATCH || mask == 65535 {
                moments.accumulate(&mut observations, gpu)?;
            }
        }
        if h == 0. {
            d.count("checked_energy_levels", levels.len());
        }
        moments.finish(t, nf, &mut d);
        return Ok(d);
    }
    let mut accepted = 0;
    let mut corr = vec![0.; n / 2 + 1];
    let mut hist = vec![0.; count + 1];
    let mut mag = Samples::new();
    let mut energy = Samples::new();
    let metropolis = Metropolis::new(t, h)?;
    let (bonds, magnetization) = sums(&spins, &adj);
    let mut state = Lattice {
        spins,
        adj,
        bonds,
        magnetization,
    };
    for sweep in 0..s.warmup + s.sweeps {
        if sweep > 0 && sweep.is_multiple_of(256) {
            progress().await;
        }
        let proposals: Vector<wishbone::prelude::Real, U64> = Vector::new(
            Axis::new(count, None),
            Random(
                &random,
                draws(2, sweep),
                Uniform(
                    Included(scalar!(Domain, U64, 0)),
                    Excluded(scalar!(Domain, U64, count as u64)),
                ),
            ),
        )?;
        let indices = proposals
            .into_tensor()
            .into_storage()
            .0
            .iter()
            .map(|x| x.native() as usize)
            .collect::<Vec<_>>();
        let flips = state.sweep(&metropolis, &indices, &unit(3, sweep)?)?;
        if sweep < s.warmup {
            continue;
        }
        accepted += flips;
        let (bonds, magnetization) = (state.bonds, state.magnetization);
        let u = magnetization as Real / nf;
        let e = -(bonds as Real) - h * magnetization as Real;
        observations.push([u, e, 1.]);
        if observations.len() == OBSERVATION_BATCH || sweep + 1 == s.warmup + s.sweeps {
            moments.accumulate(&mut observations, gpu)?;
        }
        mag.push(u.abs());
        energy.push(e);
        hist[((magnetization + count as Signed) / 2) as usize] += 1.;
        d.point("spin sums", bonds as Real, magnetization as Real);
        d.point("magnetization", sweep as Real, u);
        if h == 0. {
            let pairs = state.adj.products(&state.spins, corr.len())?;
            for (v, &sum) in corr.iter_mut().zip(&pairs) {
                *v += sum as Real / (2. * nf * s.sweeps as Real);
            }
        }
    }
    require(
        sums(&state.spins, &state.adj) == (state.bonds, state.magnetization),
        "incremental Ising totals diverged",
    )?;
    moments.finish(t, nf, &mut d);
    d.add("acceptance", accepted as Real / (nf * s.sweeps as Real));
    for (name, values) in [("tau_m", &mag), ("tau_E", &energy)] {
        if let Some(tau) = statistics::correlation_time(values, values.len() / 4, 6.) {
            d.add(name, tau);
            if name == "tau_m" {
                d.add("effective_m", mag.len() as Real / (2. * tau));
            }
        } else {
            d.missing(name, "no resolved fluctuations");
            if name == "tau_m" {
                d.missing("effective_m", "unresolved autocorrelation");
            }
        }
    }
    d.add(
        "half_shift",
        mean(&mag[mag.len() / 2..]) - mean(&mag[..mag.len() / 2]),
    );
    for (i, p) in hist.iter().enumerate() {
        d.point("histogram", 2. * i as Real / nf - 1., p / s.sweeps as Real);
    }
    if h == 0. {
        for (r, &c) in corr.iter().enumerate() {
            d.point("correlation", r as Real, c);
        }
        let g = d.curves["correlation"].clone();
        if let Some(slope) = power(
            g.iter()
                .copied()
                .filter(|&(r, v)| v > 0. && r >= 2. && r <= n as Real / 3.),
        ) {
            d.add("eta", -slope);
        }
        if let Some(statistics::Fit { slope, .. }) = fit(&g
            .iter()
            .filter(|&&(r, v)| r >= 1. && r <= n as Real / 3. && v > 0.)
            .map(|&(r, v)| (r, v.ln()))
            .collect::<Points>())
            && slope < 0.
        {
            d.add("xi", -1. / slope);
        }
    }
    Ok(d)
}
