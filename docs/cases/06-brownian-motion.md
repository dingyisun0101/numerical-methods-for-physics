# 06 · Brownian motion

[Previous](04-quantum-tunneling.md) · [Advanced usage](../README.md#advanced-usage) · [Sample results](../../results/advanced/06-brownian-motion/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](08-ising.md)

**When does a particle forget its initial velocity?** Estimate the velocity relaxation time and the diffusion coefficient, then locate the crossover between ballistic and diffusive motion.

## Independent crossover estimates

The `crossover` study repeats the whole Workflow graph three times. Each replicate uses its own seed for the same temperature and friction. Two analysis branches read the same recorded ensemble. One estimates diffusion from half the least-squares slope of mean square displacement after eight relaxation times. The other integrates the velocity autocorrelation through three relaxation times using the trapezoid rule. The final analysis checks both seed identities before comparing these estimates with the six- and five-relaxation-time windows of the main calculation. The difference measures sensitivity to the chosen window. Keep the results of independent replicates separate. The `diffusion` study instead pools local seed trials for a common fit.

Run `./physics run brownian-motion --study crossover` to inspect the [four phases](../../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/crossover/wf_configs/study.json). The report keeps one set of plots and tables per seed in files named `crossover-<seed>-…`. Compare `D_msd_late` with `D_msd` and `D_gk_reintegrated` with `D_gk` within each replicate. The shorter integral also checks the original `D_gk_short` against a fresh calculation from the saved correlation curve.

## Run the experiments

```sh
./physics run brownian-motion
```

Each of the three crossover replicates has 65,536 particles in each of two ensembles. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[particle-diffusion](../../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/campaign.json)** · How do temperature and friction determine long-time diffusion after the ballistic regime?

Study inputs include [`crossover`](../../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/crossover/wf_configs/parameters.json), [`step-bias`](../../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/step-bias/wf_configs/parameters.json), [`diffusion`](../../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/diffusion/wf_configs/parameters.json).

[Core algorithm](../../cases/advanced/06-brownian-motion/algorithm.rs) · [Simulation](../../cases/advanced/06-brownian-motion/simulation.rs) · [Settings](../../cases/advanced/06-brownian-motion/model.rs) · [Analysis](../../cases/advanced/06-brownian-motion/analysis.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

Read `Ensemble::advance` for the bath and position update. The separate
`sample` method reads both ensembles without drawing another random number.
The analysis chooses the time windows used to compare diffusion estimates.

Each member evolves two independent ensembles of equal size, one initially thermal and one at rest. The velocity decay fit uses positive correlations through 1.5 relaxation times. The displacement fit starts at six relaxation times. Compare `D_msd` and `D_gk` with `D_reference`. The diffusion study groups three independent seeds at each friction and temperature. Its reported standard errors measure variation between seeds.

![The equilibrium displacement grows while the cold ensemble approaches the thermal velocity variance.](../figures/06-brownian-motion.svg)

*Compact CPU result from the `crossover` study in reduced units.*

## Model

Use independent particles in one unbounded dimension, each with mass $m>0$. A bath has temperature $T>0$ and velocity damping rate $\gamma>0$ in inverse time. With independent standard Wiener processes $W$,

$$
dx=v\,dt,\qquad dv=-\gamma v\,dt+\sqrt{2\gamma k_BT/m}\,dW .
$$

Set $x(0)=0$. Use a Maxwellian velocity component of variance $s^2=k_BT/m$ for equilibrium measurements. A separate relaxation study starts at $v(0)=0$. Keep the two ensembles distinct.

For step $h$ and $c=e^{-\gamma h}$, the [isolated Langevin bath](https://github.com/dingyisun0101/staged-physics/blob/v0.5.0/docs/STOCHASTIC.md) gives $v_{n+1}=cv_n+s\sqrt{1-c^2}\,Z_n$ with independent standard normal draws. The displacement rule is $x_{n+1}=x_n+h(v_n+v_{n+1})/2$. This quadrature shares the sampled velocities. It approximates displacement even though the velocity update is exact. Quantify its time-step bias.

## Experiments and further checks

1. **Thermalization.** From rest, compare the transient velocity variance with $s^2(1-e^{-2\gamma t})$. At equilibrium plot the Gaussian component distribution, check $\langle mv^2\rangle=k_BT$, and fit the decay of $C_v(t)=\langle v(0)v(t)\rangle$ to estimate $\tau=1/\gamma$.
2. **Transport crossover.** Measure the equilibrium mean squared displacement $M(t)=\langle[x(t)-x(0)]^2\rangle$. Integrating the [velocity correlation](https://boulderschool.yale.edu/sites/default/files/files/lecturenotes.pdf#page=41) gives

$$
M(t)=2s^2\left[\frac{t}{\gamma}-\frac{1-e^{-\gamma t}}{\gamma^2}\right].
$$

Fit the early and late slopes of $\log M$ against $\log t$ and plot the local slope. Expect a transition from 2 to 1. Resolve times well below and above $\tau$ and omit $t=0$ from logarithmic fits.

3. **Two diffusivity measurements.** Fit the late-time slope of $M(t)$ with a free intercept and divide by two. Separately integrate $C_v(t)$, testing the tail cutoff. Compare both estimates with $D=k_BT/(m\gamma)$ across temperatures and damping rates.

## Checks and publication

Report the thermalization curve, velocity histogram, crossover plot, fitted exponents, relaxation times and a comparison of diffusion estimates. Refine $h$ at fixed physical times. Estimate uncertainty across independent trajectories, preserving time correlations when resampling. Record the random generator, seed domains and counters. Check that a restored trajectory continues the original random stream.

The [interacting fluid](10-lennard-jones.md) asks whether the same transport measurements work when collisions supply the fluctuations.
