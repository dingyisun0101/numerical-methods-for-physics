# 10 · A periodic Lennard-Jones fluid

[Previous](08-ising.md) · [Advanced usage](../README.md#advanced-usage) · [Sample results](../../results/advanced/10-lennard-jones/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md)

**Can deterministic collisions produce the same long-time transport signatures as a stochastically forced particle?** Measure equilibrium structure, pressure and self-diffusion in a three-dimensional fluid.

## Run the experiments

```sh
./physics run lennard-jones
```

343 particles per state with three seeds for each pressure estimate, and 216 or 512 particles for transport. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaigns.

**[equation-of-state](../../cases/advanced/10-lennard-jones/campaigns/equation-of-state/campaign.json)** · How does the pressure of a Lennard-Jones fluid vary with density and temperature?

Study inputs include [`liquid`](../../cases/advanced/10-lennard-jones/campaigns/equation-of-state/studies/liquid/wf_configs/parameters.json), [`equation-of-state`](../../cases/advanced/10-lennard-jones/campaigns/equation-of-state/studies/equation-of-state/wf_configs/parameters.json).

**[self-diffusion](../../cases/advanced/10-lennard-jones/campaigns/self-diffusion/campaign.json)** · Do displacement and velocity correlations give consistent self-diffusion estimates across box sizes?

Study inputs include [`conservation`](../../cases/advanced/10-lennard-jones/campaigns/self-diffusion/studies/conservation/wf_configs/parameters.json), [`transport`](../../cases/advanced/10-lennard-jones/campaigns/self-diffusion/studies/transport/wf_configs/parameters.json).

The model command runs both objectives. Use `./physics run lennard-jones self-diffusion` or `./physics run lennard-jones equation-of-state` for just one.

[Core algorithm](../../cases/advanced/10-lennard-jones/algorithm.rs) · [Simulation](../../cases/advanced/10-lennard-jones/simulation.rs) · [Settings](../../cases/advanced/10-lennard-jones/model.rs) · [Analysis](../../cases/advanced/10-lennard-jones/analysis.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

The equilibration loop can rescale velocities. Its final state is the first
sample of the production loop, where velocity Verlet advances the isolated
fluid without rescaling. The energy drift diagnostic uses production samples.

The solver keeps unwrapped coordinates for transport. Wishbone’s `Cartesian::visit_neighbors` visits each unordered neighboring pair once. Both force and radial distribution calculations use `PairSelection::All` with their own cutoffs. Wishbone chooses the search strategy and returns contacts in stable endpoint order. The model evaluates its potential and outward radial force. The force shift subtracts the tangent at the cutoff. Each interaction contributes to both particle forces, the potential and the virial. The velocity Verlet step applies the half kicks before and after a full drift.

Particles start on a simple cubic grid. During warmup the code rescales velocities every 20 steps, then removes thermal control. Production samples are five steps apart. `structure` averages the three axial wave vectors at each sampled magnitude. `transport` varies particle count and seed. Its displacement fit uses the latter half of the lag interval and its correlation integral stops at half the production duration. Both have shorter-window checks. The seed-based standard errors do not include finite-box bias.

![The first peak of the radial distribution and the short-time crossover in mean squared displacement.](../figures/10-lennard-jones.svg)

*Compact CPU result from the `liquid` study in reduced units.*

## Model

Use $N$ identical particles in a periodic cube of side $L$, with volume $V=L^3$ and number density $\rho=N/V$. Use reduced units of mass $m$, length $\sigma$, energy $\epsilon$ and time $\sigma\sqrt{m/\epsilon}$. The pair potential is

$$
u(r)=4\epsilon[(\sigma/r)^{12}-(\sigma/r)^6].
$$

Choose a fixed cutoff $r_c<L/2$. Use the nearest periodic displacement for each pair. Below the cutoff set $u_s(r)=u(r)-u(r_c)-(r-r_c)u'(r_c)$ and above or at the cutoff set $u_s=0$. Derive the radial force from $-u_s'(r)$ so force and energy both vanish continuously at $r_c$. This [shifted-force model](https://arxiv.org/abs/1012.1116) changes forces inside the cutoff. State the convention when comparing with other data.

## Experiments and further checks

1. **Pair checks.** Compare a periodic cell list with independent all-pairs [minimum-image distances](https://manual.gromacs.org/documentation/2024.4/reference-manual/algorithms/periodic-boundary-conditions.html). Include particles across opposite faces and near corners. Verify pair uniqueness, force antisymmetry, cutoff continuity and the force against a numerical energy derivative. Track unwrapped positions for transport separately from wrapped positions for search.
2. **Equilibration and conservation.** Start from nonoverlapping positions and sampled thermal velocities with center-of-mass motion removed. Specify density, initial temperature, cutoff, system size and equilibration protocol. Check stationarity of kinetic and potential energy and structure. Switch off thermal control for fixed-volume, fixed-energy production using velocity Verlet. Test total momentum and energy drift under step refinement.
3. **Structure.** Measure the radial distribution $g(r)$ for $r<L/2$. For unique pairs divide a shell count by $N(N-1)\Delta V_{\mathrm{shell}}/(2V)$ to normalize against a finite uniform reference. Report the coordination number by counting neighbors through the first minimum. Measure the static structure factor $S(\mathbf q)=\langle|\sum_j e^{i\mathbf q\cdot\mathbf r_j}|^2\rangle/N$ at nonzero reciprocal box vectors and average compatible shells.
4. **Equation of state.** For several densities and energies report the observed equilibrium temperature and pressure. With zero center-of-mass momentum use $3N-3$ kinetic degrees of freedom. Compute $P=\langle 2K+\sum_{i<j}\mathbf r_{ij}\cdot\mathbf F_{ij}\rangle/(3V)$, where $K$ is total kinetic energy, $\mathbf r_{ij}=\mathbf r_i-\mathbf r_j$ under the minimum image and $\mathbf F_{ij}$ acts on $i$. Use the same shifted interaction throughout.
5. **Transport.** Fit the long-time slope of mean squared displacement $M(t)$ with a free intercept. Independently integrate the velocity autocorrelation $C_v(t)=\langle\mathbf v(t)\cdot\mathbf v(0)\rangle$. Average over particles and time origins and estimate uncertainty with independent runs or sufficiently long blocks.

$$
D_{\mathrm{MSD}}=\lim_{t\to\infty}\frac{M(t)}{6t},
\qquad D_{\mathrm{GK}}=\frac{1}{3}\int_0^\infty C_v(t)\,dt .
$$

## Checks and publication

Compare the [two self-diffusion measurements](https://docs.lammps.org/latest/Howto_diffusion.html) across fit windows, correlation cutoffs and system sizes at fixed density. Overlapping time origins are correlated. Resolve the ballistic regime before fitting the long-time slope. Compare with [Brownian motion](06-brownian-motion.md) without assuming exponential velocity decay in the fluid.

Publish $g(r)$, coordination numbers, $S(q)$, pressure against density, energy histories, displacement curves and a table of both diffusion estimates. State which samples show fluid behavior. Establishing a coexistence curve would require a separate phase-equilibrium study.
