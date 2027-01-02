# 02 · Waves on a coupled chain

[Advanced usage](../README.md#advanced-usage) · [Sample results](../../results/advanced/02-coupled-chain/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](04-quantum-tunneling.md)

**Can a movie of the masses reveal the dispersion relation?** Estimate the frequency of each mode from the motion, then compare it with the stiffness spectrum and the exact periodic-chain prediction.

## Read one update

Start with [`advance`](../../cases/advanced/02-coupled-chain/algorithm.rs). Each call sees the previous positions of three adjacent masses and the center velocity. The spring forces add to give the discrete Laplacian times the stiffness. Divide by the mass, kick the velocity, then drift with that new velocity. Drifting with the old velocity would give forward Euler.

The [simulation](../../cases/advanced/02-coupled-chain/simulation.rs) chooses periodic edges, groups the pulse and packet experiments into columns and binds their initial conditions at the study precision. The same equation advances each column. Use `./physics run coupled-chain --quick --precision f32` to change the simulation width.

## Translating a pulse around the ring

The `pulse` study uses independent columns of one spring network. The first three columns retain the reference displacement and the real and imaginary packet components. Extra columns start with the same mean-free unit displacement shifted around the periodic ring, all at rest. The network, step size and boundary conditions are common to every column. Translation commutes with this discrete evolution. Compare each shifted displacement with the correspondingly translated reference at the sampled times and report the largest absolute discrepancy. CPU and mixed runs use identical initial data. Run `./physics run coupled-chain --study pulse --require-mixed` with [NVRTC available](../execution.md). Check `pulse-summary.json` for positive `execution.gpu_steps` and the `wishbone` provider. The counts for `stencil`, `componentwise_addition` and `linear_combination` in `usage.gpu_operations` must each equal the number of steps. In `answers.json` look for 128 pulse origins in the full profile or 32 with `--quick`. The study rejects a maximum translation error at or above 1e−8.

## Run the experiments

```sh
./physics run coupled-chain
```

Up to 256 lattice sites and 6,144 integration steps. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[wave-transport](../../cases/advanced/02-coupled-chain/campaigns/wave-transport/campaign.json)** · How does lattice dispersion determine wave propagation and the speed of a packet?

Study inputs include [`pulse`](../../cases/advanced/02-coupled-chain/campaigns/wave-transport/studies/pulse/wf_configs/parameters.json), [`resolution`](../../cases/advanced/02-coupled-chain/campaigns/wave-transport/studies/resolution/wf_configs/parameters.json), [`dispersion`](../../cases/advanced/02-coupled-chain/campaigns/wave-transport/studies/dispersion/wf_configs/parameters.json).

[Core algorithm](../../cases/advanced/02-coupled-chain/algorithm.rs) · [Simulation](../../cases/advanced/02-coupled-chain/simulation.rs) · [Settings](../../cases/advanced/02-coupled-chain/model.rs) · [Analysis](../../cases/advanced/02-coupled-chain/analysis.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

The periodic Wishbone stencil adds the left and right displacements and subtracts twice the center displacement. Multiplication by the stiffness-to-mass ratio gives the acceleration. The kick uses the old positions and the drift uses the new velocities. The ordered drift first rounds $h v_{t+h}$ to the study width and then adds $x_t$. The multiplication and addition round separately even though Wishbone dispatches them together.

The two state matrices share site and excitation axes. Every study uses three reference columns in a unit-mass spring network. A mean-free pulse excites the cosine modes in the first. The real and imaginary parts of a traveling packet occupy the next two. The `pulse` study adds a column for each remaining origin. Compare `dispersion` from downward crossings with `spectral peak`, `eigenfrequency` and `analytic`. After the trajectory finishes, each mode supplies one member of a family of complex vectors with zero imaginary inputs. One CPU Fourier call transforms only the time axis. It returns the full spectrum of each member in ascending mode order. The peak search excludes the zero frequency and stops at the highest nonnegative bin. The speed fit uses the first three positive wave numbers, so its finite-size bias matters.

![Frequencies from time samples track the normal modes, with a higher density of states near the upper band edge.](../figures/02-coupled-chain.svg)

*Compact CPU result from the `pulse` study in reduced units.*

## Model

Let $N$ identical masses $m$ lie on a ring at equilibrium spacing $a$. Write $u_n$ for a scalar displacement, not the particle's absolute coordinate. Adjacent masses are coupled harmonically with stiffness $k$. Site indices wrap modulo $N$.

$$
m\ddot u_n=k(u_{n+1}-2u_n+u_{n-1}),\qquad
\omega(q)=2\sqrt{k/m}\,\left|\sin(qa/2)\right|,
\qquad q=\frac{2\pi j}{Na}.
$$

Use signed wave numbers in the first Brillouin zone. The [site stencil](../../cases/advanced/02-coupled-chain/algorithm.rs) reads the same old generation for each column on CPU and CUDA. Its velocity-first Euler step requires $h\omega_{\max}<2$ for oscillatory stability. Use the [shared ring reference](../ring-modes.md) to test a pure mode first.

## Experiments and further checks

1. **Normal modes.** Diagonalize the positive mass-normalized stiffness matrix. Check eigenpair residuals and the uniform translation mode. Compare degenerate sine and cosine pairs as subspaces. An eigensolver may rotate the basis inside either pair.
2. **Dispersion from motion.** Start with a narrow displacement pulse, subtract its mean and set velocities to zero. Record $u_n(t)$, Fourier transform in space and time, and locate the positive-frequency peaks at excited wave numbers. Calibrate the frequency resolution with the total observation time. Reduce the time step and vary the sampling cadence to expose aliasing and integration error.
3. **Sound speed and packets.** Fit the slope of $\omega$ against $|q|$ near zero and test $c=a\sqrt{k/m}$. Increase $N$ at fixed spacing to resolve longer wavelengths. Launch a narrow-band traveling packet with consistent initial velocities and measure its envelope velocity before it wraps. Compare with $d\omega/dq$ at the carrier.
4. **Vibrational density of states.** Normalize the mode histogram to unit area, stating whether the zero mode was removed. Repeat for increasing $N$ and several bin widths. Resolve the accumulation near the upper band edge.

## Checks and publication

Plot the measured space-time Fourier power with the analytical dispersion and the eigenfrequencies overlaid. Include sound-speed fits, group-velocity errors and the density of states. Distinguish physical band curvature at fixed lattice spacing from time-discretization error. See [Radzihovsky's notes on acoustic phonons](https://www.colorado.edu/faculty/leo-radzihovsky/media/45#page=5).
