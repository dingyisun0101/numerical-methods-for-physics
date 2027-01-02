# 08 · Critical phenomena in the two-dimensional Ising model

[Previous](06-brownian-motion.md) · [Advanced usage](../README.md#advanced-usage) · [Sample results](../../results/advanced/08-ising/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](10-lennard-jones.md)

**How much can finite lattices tell us about an infinite magnet?** Estimate the critical temperature and six static critical exponents. Report which quantities the data actually resolve. Use the known solution to evaluate the estimates after fitting.

## Run the experiments

```sh
./physics run ising
```

252 zero-field chains up to 64 × 64, with 4,000 warmup and 10,000 recorded sweeps per chain. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[critical-behavior](../../cases/advanced/08-ising/campaigns/critical-behavior/campaign.json)** · Where is the Ising transition and which critical exponents can the finite lattices resolve?

Study inputs include [`magnet`](../../cases/advanced/08-ising/campaigns/critical-behavior/studies/magnet/wf_configs/parameters.json), [`enumeration`](../../cases/advanced/08-ising/campaigns/critical-behavior/studies/enumeration/wf_configs/parameters.json), [`small-chains`](../../cases/advanced/08-ising/campaigns/critical-behavior/studies/small-chains/wf_configs/parameters.json), [`scaling`](../../cases/advanced/08-ising/campaigns/critical-behavior/studies/scaling/wf_configs/parameters.json), [`field`](../../cases/advanced/08-ising/campaigns/critical-behavior/studies/field/wf_configs/parameters.json).

[Core algorithm](../../cases/advanced/08-ising/algorithm.rs) · [Simulation](../../cases/advanced/08-ising/simulation.rs) · [Settings](../../cases/advanced/08-ising/model.rs) · [Analysis](../../cases/advanced/08-ising/analysis.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

In `Lattice::sweep` every accepted proposal immediately changes the spin,
magnetization and bond total. The next proposal sees the change, even if it
selects the same site. Preserve this order when reproducing a trajectory.
The analysis combines independent chains for the crossing and scaling fits.

`enumeration` visits every four-by-four configuration and tests every possible flip. Compare it with `small-chains` at the same three temperatures. `scaling` combines seven sizes, nine temperatures and four independent chains in one Workflow study. `field` uses a separate, fixed temperature bracket. Inspect the [measured estimates and limitations](../verification.md) before interpreting the exponents. The large sweep stores each lattice row up to 64 spins in one machine word for correlation measurements. Counting disagreeing bits after periodic shifts gives the same pair sums as the direct calculation. Site proposals and acceptances retain their sequential update order.

![Binder cumulants cross near the critical temperature. The susceptibility peak grows with lattice size.](../figures/08-ising.svg)

*Compact CPU result from the `scaling` study in reduced units.*

## Magnet and sampling rule

Place spins $s_i\in\{-1,+1\}$ on a periodic $L\times L$ square lattice, $N=L^2$, with nearest-neighbor ferromagnetic coupling $J>0$ and uniform field $H$.

$$
E=-J\sum_{\langle i,j\rangle}s_i s_j-H\sum_i s_i,\qquad M=\sum_i s_i,\qquad m=M/N .
$$

Count each undirected bond once. Use $J=k_B=1$ for dimensionless measurements. At temperature $T>0$ choose a site uniformly with replacement. A flip has $\Delta E=2s_i(J\sum_{j\sim i}s_j+H)$. Accept with probability $\min(1,e^{-\Delta E/(k_BT)})$. Each subsequent proposal sees all accepted flips. One sweep is $N$ attempts, including rejected moves. See [Metropolis sampling](https://computational-physics.tripos.org/notes/monte-carlo).

The [independent energy check](../../cases/advanced/08-ising/algorithm.rs) uses Wishbone’s periodic sign products at lag one to recompute the bond sum. The model checks its incremental integer sums against a complete recount. For varying fields retain the exact bond sum and $M$ separately and form the physical energy with the specified field in the analysis and acceptance law. Do not round small fields to integers.

## Check the energy before fitting exponents

Run `./physics run ising --study enumeration`. The [enumeration code](../../cases/advanced/08-ising/algorithm.rs) sums right and downward bonds in each configuration of the four-by-four lattice. At the first occurrence of each distinct zero-field energy it constructs an undirected edge list and reduces its energy with integer spins, unit couplings and zero fields. The two energies must agree exactly. Look for `checked_energy_levels` in each series of `enumeration-summary.json`. This check covers one representative per level. The local spin-flip check still visits every configuration. The separate `scaling` study uses its own Monte Carlo trajectories.

The square lattice owns the periodic neighbor convention. The case specifies sequential Metropolis flips and accumulates named magnetization and energy moments. If a trace has no resolved fluctuations, its correlation time is unavailable. The analysis requires all replicas for a group mean and all sizes for a slope at the crossing. A missing jackknife estimate leaves the corresponding uncertainty unavailable.

## Record enough to estimate uncertainty

Record ordered samples of the bond sum and $M$, or time blocks with all required joint moments. Also retain acceptance counts, starting state, temperature, size, field, sweep coordinates and independent stream identities. At zero field compute

$$
U_4=1-\frac{\langle m^4\rangle}{3\langle m^2\rangle^2},\qquad
c_V=\frac{\langle E^2\rangle-\langle E\rangle^2}{Nk_BT^2}.
$$

Report energy and absolute magnetization per spin. Distinguish the finite-volume response $\chi=N(\langle m^2\rangle-\langle m\rangle^2)/(k_BT)$ from the fluctuation estimator $\chi_{|m|}=N(\langle m^2\rangle-\langle |m|\rangle^2)/(k_BT)$. Use the latter for the rounded peak study and label the convention on every plot. At zero field a finite equilibrated magnet can visit both orientations.

## Campaign design

| Study | Measurement and decision |
| --- | --- |
| Exact validation | Enumerate all 65,536 configurations at $L=4$ independently. Check every local energy difference against full recomputation, then compare thermal moments with Boltzmann sums at several temperatures. |
| Thermodynamics | Scan temperature from ordered and random initial states. Plot energy, absolute magnetization, specific heat, susceptibility and magnetization histograms. Determine where the production grid needs resolution. |
| Finite-size scaling | Include every size and temperature needed for a joint fit in one study. The full sweep uses 8, 12, 16, 24, 32, 48 and 64. The quick sweep uses 6, 8, 12, 16 and 24. Check equilibration and precision at each size. Estimate crossing drift, scaling ratios and logarithmic growth. |
| Correlations | Measure the translationally averaged spin correlation and a correlation length above the transition. At criticality fit the spatial decay over distances well above one lattice spacing and well below $L/2$. |
| Field response | At the estimated critical temperature, sweep positive and negative fields and multiple sizes. Resolve the region between finite-size rounding and saturation. |
| Critical slowing down | Estimate integrated autocorrelation times of energy and absolute magnetization in sweeps. Fit their dependence on size near criticality. The resulting dynamic exponent belongs to the chosen update dynamics and observable. |

If the thermodynamics pilot determines the grid, launch the production campaign separately after specifying that grid. For field response, propagate the fitted temperature uncertainty with a predeclared temperature bracket or a later study with explicit inputs. See [campaign capture and fit design](../workflow-and-campaigns.md).

## Extract the critical quantities

Use $H=0$ unless measuring field response. Let $t=(T-T_c)/T_c$ and let $G(r)$ denote the connected spin correlation at separation $r$. For the zero-field finite-volume symmetric ensemble, use the known zero signed mean in the connected subtraction. Treat any alignment or phase conditioning as a distinct estimator.

| Quantity | Estimate from simulation | Reference for the square lattice |
| --- | --- | --- |
| $k_BT_c/J$ | Interpolate crossings of $U_4(T,L)$ and $U_4(T,2L)$. Quantify their drift with size. | $2/\ln(1+\sqrt{2})\approx2.269185$ |
| $\nu$ | Fit the magnitude of the Binder slope at the estimated $T_c$ against $L^{1/\nu}$. Cross-check with $\xi\sim t^{-\nu}$ above the transition where $\xi\ll L$. | $1$ |
| $\beta$ | Fit $\langle \lvert m\rvert\rangle$ at the estimated $T_c$ against $L^{-\beta/\nu}$. | $1/8$ |
| $\gamma$ | Fit the peak of the absolute-magnetization fluctuation estimator against $L^{\gamma/\nu}$. | $7/4$ |
| $\alpha$ | Compare $c_{V,\max}=A\ln L+B$ with competing finite-size fits. Report whether a logarithm can be distinguished from a weak power. | $0$ with logarithmic divergence |
| $\eta$ | Fit $G(r)$ at criticality against $r^{-\eta}$ in two dimensions. Check stability under changes of distance range and size. | $1/4$ |
| $\delta$ | At criticality fit the magnitude of the signed mean magnetization against $\lvert H\rvert^{1/\delta}$. Check field reversal. | $15$ |

See [Gould and Tobochnik, chapter 5, table 5.1](https://people.brandeis.edu/~kuntawu/advanced_physics_laboratory/ising_Gould_ch5.pdf#page=25) for the exact benchmarks and [ALPS finite-size scaling](https://alps.comp-phys.org/tutorials/mcs/mc07/) for the Binder and collapse analysis.

## What makes the result credible?

- Compare independent chains and hot and cold starts. Set equilibration and sampling windows from diagnostics. Critical slowing down makes a fixed sweep count across sizes unreliable.
- Use [autocorrelation or blocking analysis](https://jduarte.physics.ucsd.edu/phys142/labs/lab12/lab12.html). Resample whole independent chains or sufficiently long blocks, recomputing crossings, derivatives and fits together. Propagate shared uncertainty in $T_c$ and $\nu$ into $\beta$ and $\gamma$. Report both the fitted ratios and the inferred exponents.
- Repeat the fits with the smallest sizes omitted and different temperature and distance windows. Distinguish statistical intervals from systematic shifts. Compare with an additional fit conditioned on the exact $T_c$ only if clearly labeled.
- Plot scaled magnetization and susceptibility against $tL^{1/\nu}$ using the estimated exponents. Show residuals and test the relation $2\beta+\gamma=2\nu$. Avoid choosing the exponents by eye to improve the collapse.

**Publish** the thermal curves, Binder crossings, exponent fits, correlation decay, field response, scaling collapse and a table of estimates, uncertainties, fit ranges and exact benchmarks. Include unresolved estimates and a separate autocorrelation report. Monte Carlo sweeps measure algorithmic time here.
