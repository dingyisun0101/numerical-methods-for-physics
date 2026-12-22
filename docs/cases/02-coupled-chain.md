# 02 · Waves on a coupled chain

[Previous](01-harmonic-oscillator.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](03-heat-equation.md)

**Can a movie of the masses reveal the dispersion relation?** Estimate the frequency of each mode from the motion, then compare it with the stiffness spectrum and the exact periodic-chain prediction.

## Run the experiments

```sh
./physics run coupled-chain
```

Up to 256 lattice sites and 6,144 integration steps. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[wave-transport](../../cases/02-coupled-chain/campaigns/wave-transport/campaign.json)** · How does lattice dispersion determine wave propagation and the speed of a packet?

Study inputs include [`pulse`](../../cases/02-coupled-chain/campaigns/wave-transport/studies/pulse/wf_configs/parameters.json), [`resolution`](../../cases/02-coupled-chain/campaigns/wave-transport/studies/resolution/wf_configs/parameters.json), [`dispersion`](../../cases/02-coupled-chain/campaigns/wave-transport/studies/dispersion/wf_configs/parameters.json).

[Model and analysis](../../cases/02-coupled-chain/model.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

The model evolves three columns of a unit-mass spring network. A mean-free pulse excites the cosine modes. The real and imaginary parts of a traveling packet occupy the other two columns. Compare `dispersion` from downward crossings with `spectral peak`, `eigenfrequency` and `analytic`. The speed fit uses the first three positive wave numbers, so its finite-size bias matters.

![Frequencies from time samples track the normal modes, with a higher density of states near the upper band edge.](../figures/02-coupled-chain.svg)

*Compact CPU result from the `pulse` study in reduced units.*

## Model

Let $N$ identical masses $m$ lie on a ring at equilibrium spacing $a$. Write $u_n$ for a scalar displacement, not the particle's absolute coordinate. Adjacent masses are coupled harmonically with stiffness $k$. Site indices wrap modulo $N$.

$$
m\ddot u_n=k(u_{n+1}-2u_n+u_{n-1}),\qquad
\omega(q)=2\sqrt{k/m}\,\left|\sin(qa/2)\right|,
\qquad q=\frac{2\pi j}{Na}.
$$

Use signed wave numbers in the first Brillouin zone. The [dense spring model](https://github.com/dingyisun0101/staged-physics/blob/f906a6a8632f7331b9152b1e61f3acd76a3d5253/src/model/linear_springs.rs) uses unit masses. Set its two neighbor weights per row to $k/m$ to reproduce this acceleration law. Its velocity-first Euler step requires $h\omega_{\max}<2$ for oscillatory stability. Use the [shared ring reference](../ring-modes.md) to test a pure mode first.

## Experiments and further checks

1. **Normal modes.** Diagonalize the positive mass-normalized stiffness matrix. Check eigenpair residuals and the uniform translation mode. Compare degenerate sine and cosine pairs as subspaces. An eigensolver may rotate the basis inside either pair.
2. **Dispersion from motion.** Start with a narrow displacement pulse, subtract its mean and set velocities to zero. Record $u_n(t)$, Fourier transform in space and time, and locate the positive-frequency peaks at excited wave numbers. Calibrate the frequency resolution with the total observation time. Reduce the time step and vary the sampling cadence to expose aliasing and integration error.
3. **Sound speed and packets.** Fit the slope of $\omega$ against $|q|$ near zero and test $c=a\sqrt{k/m}$. Increase $N$ at fixed spacing to resolve longer wavelengths. Launch a narrow-band traveling packet with consistent initial velocities and measure its envelope velocity before it wraps. Compare with $d\omega/dq$ at the carrier.
4. **Vibrational density of states.** Normalize the mode histogram to unit area, stating whether the zero mode was removed. Repeat for increasing $N$ and several bin widths. Resolve the accumulation near the upper band edge.

## Checks and publication

Plot the measured space-time Fourier power with the analytical dispersion and the eigenfrequencies overlaid. Include sound-speed fits, group-velocity errors and the density of states. Distinguish physical band curvature at fixed lattice spacing from time-discretization error. See [Radzihovsky's notes on acoustic phonons](https://www.colorado.edu/faculty/leo-radzihovsky/media/45#page=5).
