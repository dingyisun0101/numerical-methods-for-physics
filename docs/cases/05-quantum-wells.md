# 05 · From a box to a double well

[Previous](04-quantum-tunneling.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](06-brownian-motion.md)

**Can you predict the time it takes probability to move between wells by measuring two stationary energies?** First establish the energy law of the empty box. Then add a barrier and compare an energy difference with a clock measurement.

## Model

A particle of mass $m$ is confined to $0<x<L$ with $\psi(0)=\psi(L)=0$. On $N$ interior sites with $a=L/(N+1)$ form $H=\hbar^2 K/(2m)+\mathrm{diag}(V)$. Use the [ring difference matrix](../ring-modes.md) without wraparound entries. Keep the full diagonal $2/a^2$ even next to the walls.

For the empty box, compare the exact finite-grid and [continuum spectra](https://quantummechanics.ucsd.edu/ph130a/130_notes/node136.html) for $n=1,\ldots,N$.

$$
E_n^{\mathrm{grid}}=\frac{2\hbar^2}{ma^2}\sin^2\left(\frac{n\pi}{2(N+1)}\right),
\qquad E_n=\frac{n^2\pi^2\hbar^2}{2mL^2}.
$$

For the double well add a centered rectangular barrier of height $V_0$ and width $0<b<L$. Keep the two outer walls fixed.

## Planned studies

1. **Quantization.** Solve the Hermitian eigenproblem. Sort energies and vectors together, normalize in the grid-weighted inner product, and inspect nodes and reflection parity. Fit $E_n\propto n^p L^s$ for low modes across widths with comparable resolution. Test $p=2$, $s=-2$ and second-order energy convergence at fixed $n$.
2. **Tunnel splitting.** Scan barrier width and height. Track the lowest even and odd energies and their difference $\Delta E=E_{\mathrm{odd}}-E_{\mathrm{even}}$. Refine the barrier representation and compare the splitting to both eigenpair residuals and grid sensitivity. Treat unresolved splittings as limits on the measurement.
3. **Population transfer.** Choose signs so the equal superposition of the lowest even and odd states is concentrated on the left. Advance that initial state independently with the implicit midpoint equation

$$
(I+ihH/(2\hbar))\psi_{n+1}=(I-ihH/(2\hbar))\psi_n .
$$

Fit the left-well probability against time with a free frequency. The relative phase of the two states advances by $\Delta E\,t/\hbar$. The predicted **full** oscillation period is $2\pi\hbar/\Delta E$. Maximum transfer occurs after half a period. Refine $h$ until propagation phase error is controlled.

## Checks and publication

Show the energy ladder with eigenfunctions, the scaling fits, splitting against barrier height, and the two independent estimates of the oscillation period. Check parity, orthogonality, residuals and total probability. For nearly degenerate pairs compare subspaces before assigning parity. Reconstructing motion solely from the two measured energies would make the period comparison circular.
