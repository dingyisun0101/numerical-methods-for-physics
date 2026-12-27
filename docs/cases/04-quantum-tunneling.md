# 04 · Quantum tunneling

[Previous](02-coupled-chain.md) · [Advanced usage](../README.md#advanced-usage) · [Sample results](../../results/advanced/04-quantum-tunneling/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](06-brownian-motion.md)

**How does transmission change when the barrier becomes wider than the penetration length?** Fit the attenuation of the transmitted probability, then identify where finite bandwidth spoils a single-energy interpretation.

## Run the experiments

```sh
./physics run quantum-tunneling
```

32,768 sites for the barrier run and 131,072 for the free phase check. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[barrier-transmission](../../cases/advanced/04-quantum-tunneling/campaigns/barrier-transmission/campaign.json)** · How do barrier width and incident energy control transmission of a wave packet?

Study inputs include [`scattering`](../../cases/advanced/04-quantum-tunneling/campaigns/barrier-transmission/studies/scattering/wf_configs/parameters.json), [`free`](../../cases/advanced/04-quantum-tunneling/campaigns/barrier-transmission/studies/free/wf_configs/parameters.json), [`free-spectrum`](../../cases/advanced/04-quantum-tunneling/campaigns/barrier-transmission/studies/free-spectrum/wf_configs/parameters.json), [`distance`](../../cases/advanced/04-quantum-tunneling/campaigns/barrier-transmission/studies/distance/wf_configs/parameters.json), [`refinement`](../../cases/advanced/04-quantum-tunneling/campaigns/barrier-transmission/studies/refinement/wf_configs/parameters.json), [`attenuation`](../../cases/advanced/04-quantum-tunneling/campaigns/barrier-transmission/studies/attenuation/wf_configs/parameters.json), [`resonances`](../../cases/advanced/04-quantum-tunneling/campaigns/barrier-transmission/studies/resonances/wf_configs/parameters.json).

[Core algorithm](../../cases/advanced/04-quantum-tunneling/algorithm.rs) · [Simulation](../../cases/advanced/04-quantum-tunneling/simulation.rs) · [Settings](../../cases/advanced/04-quantum-tunneling/model.rs) · [Analysis](../../cases/advanced/04-quantum-tunneling/analysis.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

Follow `strang` in the algorithm for the order of the five operations. The two half steps
reuse one potential multiplier on the position axis. The kinetic multiplier lives on the distinct wave number axis. The simulation prepares the signal and both
multipliers once, then submits that sequence to the generic spectral program.

The model composes five transitions per step. A [resident CUDA block](https://github.com/dingyisun0101/staged-math/blob/v0.8.0/src/spectral/resident.rs) can execute the whole sequence with a reusable cuFFT plan. `free-spectrum` is a large free-packet phase check suitable for [testing CUDA](../execution.md). `attenuation` selects widths of at least 1.5 with transmission above 1e−10, incident over-barrier weight below 10% of transmission and final plateau change below 5%. `resonances` reports only sampled local maxima, with neighboring energies as brackets. The [small-grid test](../../cases/tests/reference.rs) compares the split propagator with independent periodic diagonalization.

![The time-dependent scattering fractions and width-dependent transmission compared with the continuum average.](../figures/04-quantum-tunneling.svg)

*Compact CPU result from the `attenuation` study in reduced units.*

## Model

A particle of mass $m$ moves on a long periodic interval. A rectangular barrier has height $V_0>0$ and width $b$. The potential vanishes elsewhere. Propagate

$$
i\hbar\partial_t\psi=\left(-\frac{\hbar^2}{2m}\partial_x^2+V(x)\right)\psi.
$$

Start well to the left of the barrier with $\psi(x,0)\propto\exp[-(x-x_0)^2/(4\sigma_x^2)+ik_0x]$, $k_0>0$. Normalize with the grid spacing. Resolve the wavelength and the barrier on the grid. Choose $k_0\sigma_x$ large enough to control the negative-momentum tail and measure that tail. Use $\hbar=m=1$ for the initial dimensionless study.

## Experiments and further checks

1. **Free motion.** Use the same discrete kinetic energy as the [ring experiment](../ring-modes.md). For a step $h$, multiply by $\exp[-ihV/(2\hbar)]$, Fourier transform, multiply each mode by $\exp[-ih\hbar\lambda_j/(2m)]$, inverse transform and repeat the potential half step. Verify the free phase, packet motion and norm. See the [split-operator Fourier method](https://www.mcc.uiuc.edu/summerschool/2006/presentations/Batista_AIMD_Sim.pdf#page=6).
2. **Barrier scattering.** Scan incident central energy, barrier height and width. After separation integrate the density in three disjoint regions to obtain reflection $R$, probability still in the barrier $B$ and transmission $T$. Require $R+B+T$ to account for the initial norm. Measure a plateau before any periodic return. Double the available propagation distance to check it.
3. **Attenuation.** For central energy $E<V_0$, define $\kappa=\sqrt{2m(V_0-E)}/\hbar$. Fit the slope of $\log T$ against $b$ in a resolved, opaque, narrow-band regime. Compare with $-2\kappa$. Inspect the spectrum of the transmitted packet and estimate the contribution of energies above the barrier before identifying a tunneling regime.
4. **Resonances.** Locate transmission maxima above the barrier and test how packet width changes their contrast. Compare the continuum prediction after grid refinement with the [stationary transmission](https://openstax.org/books/university-physics-volume-3/pages/7-6-the-quantum-tunneling-of-particles-through-potential-barriers) averaged over the normalized [incident momentum distribution](https://qm.qft.org/wave-mechanics/wave-packets-and-scattering/).

## Checks and publication

On a small grid compare against eigenmode propagation of the same **periodic** Hamiltonian. Refine both time step and grid, keeping barrier edges fixed in physical coordinates. A well-preserved norm alone cannot validate a phase or transmission estimate.

Publish packet snapshots, a transmission map against energy and width, and the attenuation fit with uncertainties from refinement and window selection. Flag probabilities below the resolved numerical floor.
