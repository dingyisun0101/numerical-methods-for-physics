# 04 · Quantum tunneling

[Previous](03-heat-equation.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](05-quantum-wells.md)

**How does transmission change when the barrier becomes wider than the penetration length?** Fit the attenuation of the transmitted probability, then identify where finite bandwidth spoils a single-energy interpretation.

## Model

A particle of mass $m$ moves on a long periodic interval. A rectangular barrier has height $V_0>0$ and width $b$. The potential vanishes elsewhere. Propagate

$$
i\hbar\partial_t\psi=\left(-\frac{\hbar^2}{2m}\partial_x^2+V(x)\right)\psi.
$$

Start well to the left of the barrier with $\psi(x,0)\propto\exp[-(x-x_0)^2/(4\sigma_x^2)+ik_0x]$, $k_0>0$. Normalize with the grid spacing. Resolve the wavelength and the barrier on the grid. Choose $k_0\sigma_x$ large enough to control the negative-momentum tail and measure that tail. Use $\hbar=m=1$ for the initial dimensionless study.

## Planned studies

1. **Free motion.** Use the same discrete kinetic energy as the [ring experiment](../ring-modes.md). For a step $h$, multiply by $\exp[-ihV/(2\hbar)]$, Fourier transform, multiply each mode by $\exp[-ih\hbar\lambda_j/(2m)]$, inverse transform and repeat the potential half step. Verify the free phase, packet motion and norm. See the [split-operator Fourier method](https://www.mcc.uiuc.edu/summerschool/2006/presentations/Batista_AIMD_Sim.pdf#page=6).
2. **Barrier scattering.** Scan incident central energy, barrier height and width. After separation integrate the density in three disjoint regions to obtain reflection $R$, probability still in the barrier $B$ and transmission $T$. Require $R+B+T$ to account for the initial norm. Measure a plateau before any periodic return. Double the available propagation distance to check it.
3. **Attenuation.** For central energy $E<V_0$, define $\kappa=\sqrt{2m(V_0-E)}/\hbar$. Fit the slope of $\log T$ against $b$ in a resolved, opaque, narrow-band regime. Compare with $-2\kappa$. Inspect the spectrum of the transmitted packet and estimate the contribution of energies above the barrier before identifying a tunneling regime.
4. **Resonances.** Locate transmission maxima above the barrier and test how packet width changes their contrast. Compare the continuum prediction after grid refinement with the [stationary transmission](https://openstax.org/books/university-physics-volume-3/pages/7-6-the-quantum-tunneling-of-particles-through-potential-barriers) averaged over the normalized [incident momentum distribution](https://qm.qft.org/wave-mechanics/wave-packets-and-scattering/).

## Checks and publication

On a small grid compare against eigenmode propagation of the same **periodic** Hamiltonian. Refine both time step and grid, keeping barrier edges fixed in physical coordinates. A well-preserved norm alone cannot validate a phase or transmission estimate.

Publish packet snapshots, a transmission map against energy and width, and the attenuation fit with uncertainties from refinement and window selection. Flag probabilities below the resolved numerical floor.
