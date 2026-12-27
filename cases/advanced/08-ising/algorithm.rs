use staged_math::{
    lattice::Square,
    random::{Draws, Purpose},
};
fn sums(spins: &Matrix<Signed>, adj: &Square) -> (Signed, Signed) {
    let bonds = adj
        .sites()
        .indices()
        .map(|i| *spins.site(i) * adj.forward(i).map(|j| *spins.site(j)).sum::<Signed>())
        .sum();
    (bonds, spins.sum())
}
// The zero-field energy change is one of -8, -4, 0, 4, 8.
// The field contribution depends on the spin sign, so there are ten rates.
struct Metropolis {
    probability: Matrix<Real>,
}

impl Metropolis {
    fn new(temperature: Real, field: Real) -> Result<Self> {
        let spins = Axis::named("spin sign", 2)?;
        let changes = Axis::named("bond energy change", 5)?;
        let probability = spins.matrix(&changes, |row, column| {
            let spin = 2. * row as Real - 1.;
            let bond_change = 4. * (column as Real - 2.);
            let delta = bond_change + 2. * spin * field;
            (-delta / temperature).exp().min(1.)
        })?;
        Ok(Self { probability })
    }
    fn accepts(&self, spin: Signed, bond_change: Signed, draw: Real) -> bool {
        let row = usize::from(spin > 0);
        let column = ((bond_change + 8) / 4) as usize;
        draw < self.probability[(row, column)]
    }
}

fn bond_energy_change(spins: &Matrix<Signed>, adj: &Square, i: usize) -> Signed {
    2 * *spins.site(i) * adj.neighbors(i).map(|j| *spins.site(j)).sum::<Signed>()
}
struct Lattice {
    spins: Matrix<Signed>,
    adj: Square,
    bonds: Signed,
    magnetization: Signed,
}
impl Lattice {
    /// Each proposal sees every previously accepted flip in this sweep.
    fn sweep(
        &mut self,
        metropolis: &Metropolis,
        proposals: Draws,
        acceptance: Draws,
    ) -> Result<usize> {
        let mut accepted = 0;
        for attempt in self.adj.sites().indices() {
            let i = proposals.choose(attempt, self.adj.sites())?;
            let change = bond_energy_change(&self.spins, &self.adj, i);
            let spin = *self.spins.site(i);
            if metropolis.accepts(spin, change, acceptance.uniform(attempt)) {
                self.magnetization -= 2 * spin;
                self.bonds -= change;
                *self.spins.site_mut(i) *= -1;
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
    fn add(&mut self, m: Real, e: Real, w: Real) {
        let z = m * m;
        self.weight += w;
        self.magnetization += w * m;
        self.absolute += w * m.abs();
        self.second += w * z;
        self.fourth += w * (z * z);
        self.energy += w * e;
        self.energy_squared += w * (e * e);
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
fn packed_correlations_match_direct_pairs() {
    for n in [4, 7, 24, 48, 63, 64, 65] {
        let adj = Square::periodic(n).unwrap();
        let spins = adj
            .field(|i| if (i * i + 17 * i) % 37 < 15 { 1 } else { -1 })
            .unwrap();
        let mut sums = Axis::named("separation", n / 2 + 1).unwrap().vector(|_| 0);
        adj.sign_products(&spins, &mut sums).unwrap();
        for (r, &actual) in sums.iter().enumerate() {
            let mut expected = 0;
            for y in 0..n {
                for x in 0..n {
                    expected += spins[(y, x)] * (spins[(y, (x + r) % n)] + spins[((y + r) % n, x)]);
                }
            }
            assert_eq!(actual, expected);
        }
    }
}

/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    seed: u64,
    bond_energy: impl Fn(&Matrix<Signed>, &Square) -> Result<Signed>,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let (n, t, h) = (s.n, s.temperature, s.field);
    let count = n * n;
    let nf = count as Real;
    let adj = Square::periodic(n)?;
    let random = rng(seed);
    let initial = random.draws(Purpose::fixed("spin initialization", 1), 0);
    let mut spins = adj.field(|i| {
        if s.replica % 2 == 1 && initial.uniform::<Real>(i) < 0.5 {
            -1
        } else {
            1
        }
    })?;
    let mut d = Data::default();
    let mut moments = Moments::default();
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
                    bond_energy(&spins, &adj)? == -b,
                    "staged Ising energy mismatch",
                )?;
            }
            let e = -(b as Real) - h * m as Real;
            for i in 0..count {
                let de = bond_energy_change(&spins, &adj, i);
                *spins.site_mut(i) *= -1;
                let (after, next) = sums(&spins, &adj);
                *spins.site_mut(i) *= -1;
                require(
                    b - after == de && next == m - 2 * *spins.site(i),
                    "local energy disagreement",
                )?;
            }
            moments.add(m as Real / nf, e, ((-(2. + h.abs()) * nf - e) / t).exp());
        }
        if h == 0. {
            d.count("checked_energy_levels", levels.len());
        }
        moments.finish(t, nf, &mut d);
        return Ok(d);
    }
    let mut accepted = 0;
    let lags = Axis::named("separation", n / 2 + 1)?;
    let mut corr = lags.vector(|_| 0.);
    let mut pairs = lags.vector(|_| 0);
    let mut hist = Axis::named("magnetization", count + 1)?.vector(|_| 0.);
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
        let proposals = random.draws(Purpose::fixed("spin proposal", 2), sweep);
        let acceptance = random.draws(Purpose::fixed("acceptance", 3), sweep);
        let flips = state.sweep(&metropolis, proposals, acceptance)?;
        if sweep < s.warmup {
            continue;
        }
        accepted += flips;
        let (bonds, magnetization) = (state.bonds, state.magnetization);
        let u = magnetization as Real / nf;
        let e = -(bonds as Real) - h * magnetization as Real;
        moments.add(u, e, 1.);
        mag.push(u.abs());
        energy.push(e);
        hist[((magnetization + count as Signed) / 2) as usize] += 1.;
        d.point("spin sums", bonds as Real, magnetization as Real);
        d.point("magnetization", sweep as Real, u);
        if h == 0. {
            state.adj.sign_products(&state.spins, &mut pairs)?;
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
