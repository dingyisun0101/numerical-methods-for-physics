# 05 · From a box to a double well

[Previous](03-heat-equation.md) · [Basic usage](../README.md#basic-usage) · [Sample results](../../results/basic/05-quantum-wells/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](09-capacitor.md)

**Can you predict the time it takes probability to move between wells by measuring two stationary energies?** First establish the energy law of the empty box. Then add a barrier and compare an energy difference with a clock measurement.

## Run the experiments

```sh
./physics run quantum-wells
```

Up to 511 interior points, with 18,000 steps for the splitting scan. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[tunnel-splitting](../../cases/basic/05-quantum-wells/campaigns/tunnel-splitting/campaign.json)** · Does the energy splitting predict the transfer period between wells?

Study inputs include [`transfer`](../../cases/basic/05-quantum-wells/campaigns/tunnel-splitting/studies/transfer/wf_configs/parameters.json), [`box`](../../cases/basic/05-quantum-wells/campaigns/tunnel-splitting/studies/box/wf_configs/parameters.json), [`refine`](../../cases/basic/05-quantum-wells/campaigns/tunnel-splitting/studies/refine/wf_configs/parameters.json), [`splitting`](../../cases/basic/05-quantum-wells/campaigns/tunnel-splitting/studies/splitting/wf_configs/parameters.json).

[Core algorithm](../../cases/basic/05-quantum-wells/algorithm.rs) · [Simulation](../../cases/basic/05-quantum-wells/simulation.rs) · [Settings](../../cases/basic/05-quantum-wells/model.rs) · [Analysis](../../cases/basic/05-quantum-wells/analysis.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

`DifferenceOperator` specifies a diagonal potential and a nearest-neighbor Laplacian with Dirichlet walls. Both inverse iteration and midpoint propagation use the same
[tridiagonal factorization](https://github.com/dingyisun0101/staged-math/blob/v0.8.0/src/linear.rs).
The case builds a real Hamiltonian for mode refinement and a complex system
for the midpoint increment. Each reuses its factors for subsequent right-hand
sides. The [regression tests](../../cases/tests/reference.rs) compare the
lowest four box energies with the discrete spectrum and check parity,
normalization and the transfer period for a fine barrier grid.

`box` varies both grid size and length. It checks every level against the discrete spectrum and fits the lowest four modes of the first grid. For a symmetric barrier, compare the ground-doublet gap and predicted period with downward crossings of the left probability. The initial state uses the two lowest eigenvectors. The time evolution uses a separate tridiagonal solve. Inspect `parity_0`, `parity_1`, `residual` and `norm_error` as well as the period ratio.

![Even and odd stationary states combine into a packet that periodically moves between the wells.](../figures/05-quantum-wells.svg)

*Compact CPU result from the `transfer` study in reduced units.*

## Model

A particle of mass $m$ is confined to $0<x<L$ with $\psi(0)=\psi(L)=0$. On $N$ interior sites with $a=L/(N+1)$ form $H=\hbar^2 K/(2m)+\mathrm{diag}(V)$. Use the [ring difference matrix](../ring-modes.md) without wraparound entries. Keep the full diagonal $2/a^2$ even next to the walls.

For the empty box, compare the exact finite-grid and [continuum spectra](https://quantummechanics.ucsd.edu/ph130a/130_notes/node136.html) for $n=1,\ldots,N$.

$$
E_n^{\mathrm{grid}}=\frac{2\hbar^2}{ma^2}\sin^2\left(\frac{n\pi}{2(N+1)}\right),
\qquad E_n=\frac{n^2\pi^2\hbar^2}{2mL^2}.
$$

For the double well add a centered rectangular barrier of height $V_0$ and width $0<b<L$. Keep the two outer walls fixed.

The [solver](../../cases/basic/05-quantum-wells/algorithm.rs) refines the lowest four eigenvectors by inverse iteration when roundoff in a matrix entry exceeds the spectral check's absolute tolerance. It reorthogonalizes each vector and evaluates the Rayleigh quotient using squared differences across bonds. The check on the gap still requires a separation above 100 times the largest residual component and opposite reflection parity.

## Experiments and further checks

1. **Quantization.** Solve the Hermitian eigenproblem. Sort energies and vectors together, normalize in the grid-weighted inner product, and inspect nodes and reflection parity. Fit $E_n\propto n^p L^s$ for low modes across widths with comparable resolution. Test $p=2$, $s=-2$ and second-order energy convergence at fixed $n$.
2. **Tunnel splitting.** Scan barrier width and height. Track the lowest even and odd energies and their difference $\Delta E=E_{\mathrm{odd}}-E_{\mathrm{even}}$. Refine the barrier representation and compare the splitting to both eigenpair residuals and grid sensitivity. Treat unresolved splittings as limits on the measurement.
3. **Population transfer.** Choose signs so the equal superposition of the lowest even and odd states is concentrated on the left. Advance that initial state independently with the implicit midpoint equation

$$
(I+ihH/(2\hbar))\psi_{n+1}=(I-ihH/(2\hbar))\psi_n .
$$

The implementation solves for the increment $\delta=\psi_{n+1}-\psi_n$ using the right-hand side $-ihH\psi_n/\hbar$. It forms spatial differences before multiplying by $1/a^2$. This reduces cancellation on fine grids without renormalizing the evolving wavefunction.

Fit the left-well probability against time with a free frequency. The relative phase of the two states advances by $\Delta E\,t/\hbar$. The predicted **full** oscillation period is $2\pi\hbar/\Delta E$. Maximum transfer occurs after half a period. Refine $h$ until propagation phase error is controlled.

## Checks and publication

Show the energy ladder with eigenfunctions, the scaling fits, splitting against barrier height, and the two independent estimates of the oscillation period. Check parity, orthogonality, residuals and total probability. For nearly degenerate pairs compare subspaces before assigning parity. Reconstructing motion solely from the two measured energies would make the period comparison circular.
