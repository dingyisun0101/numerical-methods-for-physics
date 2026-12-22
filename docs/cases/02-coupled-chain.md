# 02 · Waves on a coupled chain

[Previous](01-harmonic-oscillator.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](03-heat-equation.md)

**Can a movie of the masses reveal the dispersion relation?** Estimate the frequency of each mode from the motion, then compare it with the stiffness spectrum and the exact periodic-chain prediction.

## Model

Let $N$ identical masses $m$ lie on a ring at equilibrium spacing $a$. Write $u_n$ for a scalar displacement, not the particle's absolute coordinate. Adjacent masses are coupled harmonically with stiffness $k$. Site indices wrap modulo $N$.

$$
m\ddot u_n=k(u_{n+1}-2u_n+u_{n-1}),\qquad
\omega(q)=2\sqrt{k/m}\,\left|\sin(qa/2)\right|,
\qquad q=\frac{2\pi j}{Na}.
$$

Use signed wave numbers in the first Brillouin zone. The [dense spring model](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/src/model/linear_springs.rs) uses unit masses. Set its two neighbor weights per row to $k/m$ to reproduce this acceleration law. Its velocity-first Euler step requires $h\omega_{\max}<2$ for oscillatory stability. Use the [shared ring reference](../ring-modes.md) to test a pure mode first.

## Planned studies

1. **Normal modes.** Diagonalize the positive mass-normalized stiffness matrix. Check eigenpair residuals and the uniform translation mode. Compare degenerate sine and cosine pairs as subspaces. An eigensolver may rotate the basis inside either pair.
2. **Dispersion from motion.** Start with a narrow displacement pulse, subtract its mean and set velocities to zero. Record $u_n(t)$, Fourier transform in space and time, and locate the positive-frequency peaks at excited wave numbers. Calibrate the frequency resolution with the total observation time. Reduce the time step and vary the sampling cadence to expose aliasing and integration error.
3. **Sound speed and packets.** Fit the slope of $\omega$ against $|q|$ near zero and test $c=a\sqrt{k/m}$. Increase $N$ at fixed spacing to resolve longer wavelengths. Launch a narrow-band traveling packet with consistent initial velocities and measure its envelope velocity before it wraps. Compare with $d\omega/dq$ at the carrier.
4. **Vibrational density of states.** Normalize the mode histogram to unit area, stating whether the zero mode was removed. Repeat for increasing $N$ and several bin widths. Resolve the accumulation near the upper band edge.

## Checks and publication

Plot the measured space-time Fourier power with the analytical dispersion and the eigenfrequencies overlaid. Include sound-speed fits, group-velocity errors and the density of states. Distinguish physical band curvature at fixed lattice spacing from time-discretization error. See [Radzihovsky's notes on acoustic phonons](https://www.colorado.edu/faculty/leo-radzihovsky/media/45#page=5).
