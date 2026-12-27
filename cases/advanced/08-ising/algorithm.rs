use staged_math::random::{RandomReal, RandomStep};

fn neighbors(n: usize) -> Vec<[usize; 4]> {
    (0..n * n)
        .map(|i| {
            let x = i % n;
            let y = i / n;
            [
                y * n + (x + 1) % n,
                y * n + (x + n - 1) % n,
                (i + n) % (n * n),
                ((y + n - 1) % n) * n + x,
            ]
        })
        .collect()
}
fn sums(spins: &[Signed], adj: &[[usize; 4]]) -> (Signed, Signed) {
    let bonds = adj
        .iter()
        .enumerate()
        .map(|(i, p)| spins[i] * (spins[p[0]] + spins[p[2]]))
        .sum();
    (bonds, spins.iter().sum())
}
// The zero-field energy change is one of -8, -4, 0, 4, 8.
// The field contribution depends on the spin sign, so there are ten rates.
struct Metropolis {
    probability: [[Real; 5]; 2],
}

impl Metropolis {
    fn new(temperature: Real, field: Real) -> Self {
        let probability = std::array::from_fn(|row| {
            let spin = 2. * row as Real - 1.;
            std::array::from_fn(|column| {
                let bond_change = 4. * (column as Real - 2.);
                let energy_change = bond_change + 2. * spin * field;
                (-energy_change / temperature).exp().min(1.)
            })
        });
        Self { probability }
    }

    fn accepts(&self, spin: Signed, bond_change: Signed, draw: Real) -> bool {
        let row = usize::from(spin > 0);
        let column = ((bond_change + 8) / 4) as usize;
        draw < self.probability[row][column]
    }
}

fn bond_energy_change(spins: &[Signed], adj: &[[usize; 4]], i: usize) -> Signed {
    2 * spins[i] * adj[i].iter().map(|&j| spins[j]).sum::<Signed>()
}
struct Lattice<'a> {
    spins: &'a mut [Signed],
    adj: &'a [[usize; 4]],
    bonds: Signed,
    magnetization: Signed,
}
impl Lattice<'_> {
    /// Each proposal sees every previously accepted flip in this sweep.
    fn sweep(
        &mut self,
        metropolis: &Metropolis,
        proposals: RandomStep,
        acceptance: RandomStep,
    ) -> Result<usize> {
        let count = self.spins.len();
        let mut accepted = 0;
        for attempt in 0..count {
            let i = proposals
                .event(attempt as u64, 0)
                .uniform_index(count as u64)?
                .ok_or("empty lattice")? as usize;
            let change = bond_energy_change(self.spins, self.adj, i);
            let draw = Real::unit(acceptance.event(attempt as u64, 0), 0);
            if metropolis.accepts(self.spins[i], change, draw) {
                self.magnetization -= 2 * self.spins[i];
                self.bonds -= change;
                self.spins[i] *= -1;
                accepted += 1;
            }
        }
        Ok(accepted)
    }
}

fn tau(v: &[Real]) -> Real {
    let avg = mean(v);
    let var = v.iter().map(|x| (x - avg).powi(2)).sum::<Real>();
    let mut t = 0.5;
    if var == 0. {
        return v.len() as Real;
    }
    for lag in 1..v.len() / 4 {
        let c = v
            .iter()
            .zip(&v[lag..])
            .map(|(x, y)| (x - avg) * (y - avg))
            .sum::<Real>()
            / var;
        if c <= 0. || lag as Real > 6. * t {
            break;
        }
        t += c;
    }
    t
}
/// Weighted sufficient statistics for exact enumeration or unit-weight Monte Carlo.
#[derive(Default)]
struct Moments {
    sum: [Real; 9],
}
impl Moments {
    fn add(&mut self, m: Real, e: Real, w: Real) {
        let z = m * m;
        for (a, x) in
            self.sum
                .iter_mut()
                .zip([1., m, m.abs(), z, z * z, e, e * e, z * e, z * z * e])
        {
            *a += w * x;
        }
    }
    fn finish(&self, t: Real, n: Real, d: &mut Data) {
        let [_, m, a, b, c, e, ee, be, ce] = self.sum.map(|x| x / self.sum[0]);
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
// Count unlike pairs on each periodic axis. One bit encodes the sign of a spin.
// Above a machine word in width use the direct estimator for arbitrary grids.
fn axis_sums(spins: &[Signed], n: usize, sums: &mut [Signed]) {
    if n <= 64 {
        let mut rows = [0u64; 64];
        for (bits, row) in rows.iter_mut().zip(spins.chunks_exact(n)) {
            *bits = row.iter().fold(0, |b, &s| (b << 1) | u64::from(s > 0));
        }
        let mask = u64::MAX >> (64 - n);
        sums[0] = (2 * n * n) as Signed;
        for (r, total) in sums.iter_mut().enumerate().skip(1) {
            let mut unlike = 0;
            for y in 0..n {
                let row = rows[y];
                let shifted = ((row >> r) | (row << (n - r))) & mask;
                unlike += (row ^ shifted).count_ones() + (row ^ rows[(y + r) % n]).count_ones();
            }
            *total = (2 * n * n) as Signed - 2 * unlike as Signed;
        }
    } else {
        for (r, total) in sums.iter_mut().enumerate() {
            *total = spins
                .iter()
                .enumerate()
                .map(|(i, &s)| {
                    s * (spins[i / n * n + (i % n + r) % n] + spins[(i + r * n) % spins.len()])
                })
                .sum();
        }
    }
}

#[test]
fn flip_table_includes_field_sign_and_rejects_threshold_equality() {
    let temperature = 2.0;
    let field = 0.5;
    let rule = Metropolis::new(temperature, field);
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
        let spins: Vec<_> = (0..n * n)
            .map(|i| if (i * i + 17 * i) % 37 < 15 { 1 } else { -1 })
            .collect();
        let mut sums = vec![0; n / 2 + 1];
        axis_sums(&spins, n, &mut sums);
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
}

/// Compute one result, yielding between complete numerical blocks.
pub(crate) async fn solve(
    s: &Settings<Real>,
    seed: u64,
    bond_energy: impl Fn(&[Signed], &[[usize; 4]]) -> Result<Signed>,
    mut progress: impl AsyncFnMut(),
) -> Result<Data> {
    let (n, t, h) = (s.n, s.temperature, s.field);
    let count = n * n;
    let nf = count as Real;
    let adj = neighbors(n);
    let random = rng(seed);
    let mut spins: Vec<Signed> = (0..count)
        .map(|i| {
            if s.replica % 2 == 1 && Real::unit(random.at(0, 1).event(i as u64, 0), 0) < 0.5 {
                -1
            } else {
                1
            }
        })
        .collect();
    let mut d = Data::default();
    let mut moments = Moments::default();
    for (key, val) in [
        ("size", n as Real),
        ("T", t),
        ("field", h),
        ("replica", s.replica as Real),
    ] {
        d.add(key, val);
    }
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
                spins[i] *= -1;
                let (after, next) = sums(&spins, &adj);
                spins[i] *= -1;
                require(
                    b - after == de && next == m - 2 * spins[i],
                    "local energy disagreement",
                )?;
            }
            moments.add(m as Real / nf, e, ((-(2. + h.abs()) * nf - e) / t).exp());
        }
        if h == 0. {
            d.add("checked_energy_levels", levels.len() as Real);
        }
        moments.finish(t, nf, &mut d);
        return Ok(d);
    }
    let mut accepted = 0;
    let mut corr = vec![0.; n / 2 + 1];
    let mut pairs = vec![0; corr.len()];
    let mut hist = vec![0.; count + 1];
    let mut mag = vec![];
    let mut energy = vec![];
    let metropolis = Metropolis::new(t, h);
    let (bonds, magnetization) = sums(&spins, &adj);
    let mut state = Lattice {
        spins: &mut spins,
        adj: &adj,
        bonds,
        magnetization,
    };
    for sweep in 0..s.warmup + s.sweeps {
        if sweep > 0 && sweep.is_multiple_of(256) {
            progress().await;
        }
        let proposals = random.at(sweep as u64, 2);
        let acceptance = random.at(sweep as u64, 3);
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
            axis_sums(state.spins, n, &mut pairs);
            for (v, &sum) in corr.iter_mut().zip(&pairs) {
                *v += sum as Real / (2. * nf * s.sweeps as Real);
            }
        }
    }
    require(
        sums(state.spins, &adj) == (state.bonds, state.magnetization),
        "incremental Ising totals diverged",
    )?;
    moments.finish(t, nf, &mut d);
    d.add("acceptance", accepted as Real / (nf * s.sweeps as Real));
    d.add("tau_m", tau(&mag));
    d.add("tau_E", tau(&energy));
    d.add("effective_m", mag.len() as Real / (2. * tau(&mag)));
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
                .filter(|&(r, _)| r >= 2. && r <= n as Real / 3.),
        ) {
            d.add("eta", -slope);
        }
        if let Some((slope, _, _)) = fit(&g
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
