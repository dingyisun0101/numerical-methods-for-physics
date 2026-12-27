# 09 · Capacitance and fringing fields

[Previous](05-quantum-wells.md) · [Basic usage](../README.md#basic-usage) · [Sample results](../../results/basic/09-capacitor/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md)

**How far does the ideal parallel-plate law survive when the plates have edges?** Estimate capacitance per unit length from two observables and determine where the geometry changes the scaling.

## Run the experiments

```sh
./physics run capacitor
```

Up to 512 intervals on each axis, with nine gaps on the 384-interval plate grid. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[finite-plate-capacitance](../../cases/basic/09-capacitor/campaigns/finite-plate-capacitance/campaign.json)** · How does fringing change the dependence of capacitance on plate spacing?

Study inputs include [`fringing`](../../cases/basic/09-capacitor/campaigns/finite-plate-capacitance/studies/fringing/wf_configs/parameters.json), [`uniform`](../../cases/basic/09-capacitor/campaigns/finite-plate-capacitance/studies/uniform/wf_configs/parameters.json), [`harmonic`](../../cases/basic/09-capacitor/campaigns/finite-plate-capacitance/studies/harmonic/wf_configs/parameters.json), [`mesh`](../../cases/basic/09-capacitor/campaigns/finite-plate-capacitance/studies/mesh/wf_configs/parameters.json), [`enclosure`](../../cases/basic/09-capacitor/campaigns/finite-plate-capacitance/studies/enclosure/wf_configs/parameters.json), [`spacing`](../../cases/basic/09-capacitor/campaigns/finite-plate-capacitance/studies/spacing/wf_configs/parameters.json).

[Core algorithm](../../cases/basic/09-capacitor/algorithm.rs) · [Simulation](../../cases/basic/09-capacitor/simulation.rs) · [Settings](../../cases/basic/09-capacitor/model.rs) · [Analysis](../../cases/basic/09-capacitor/analysis.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

Trace the free-node map in `Grid::assemble`. Fixed potentials enter `rhs`,
while `laplacian` only reads unknowns. The case checks the true residual,
records whether the requested target was met and compares the charge and
energy estimates of capacitance.

Read `residual` against `threshold` in the measurements. The `flags.target_met` entry in the summary is true only when the recomputed residual passes. The strip geometry omits `reference_error` because it lacks a closed-form reference. The report counts missed targets across the sweep. In double precision a miss stops the solve. Single precision can return an estimate when the scaled residual $\lVert b-Ax\rVert_2/(8\lVert x\rVert_2+\lVert b\rVert_2)$ is at most eight machine epsilons. The factor 8 bounds the absolute row sum of the unscaled five-point matrix. This check measures residual size relative to the problem scale. Use double precision for the prescribed tolerance study.

The model uses unit voltage difference and permittivity. It eliminates fixed values before the matrix-free solve. `uniform` uses a linear boundary profile and `harmonic` a smooth analytic solution. `mesh` varies resolution and tolerance independently. Check `residual` against `threshold` and compare `C_charge` with `C_energy`. Each `potential row` stores horizontal coordinate and potential. A `field row` contains the two field components in increasing interior column order.

![Potential measured on the symmetry axis and the convergence history of conjugate gradients.](../figures/09-capacitor.svg)

*Compact CPU result from the `fringing` study in reduced units.*

## Model

Use a two-dimensional cross-section invariant along the third direction. Place two identical thin conducting strips of width $w$ a distance $d$ apart in a homogeneous linear dielectric of permittivity $\epsilon$. Center them symmetrically in a grounded rectangle. Drive the strips at $+\Delta V/2$ and $-\Delta V/2$. The dielectric has no free volume charge.

$$
\nabla^2\phi=0,\qquad \mathbf E=-\nabla\phi,\qquad
\sigma_f=\epsilon\mathbf E\cdot\mathbf n .
$$

Here $\mathbf n$ points out of a conductor into the dielectric. Integrate both exposed faces of each strip. With symmetry, the conductor charges per unit length are equal and opposite. Quantities marked with a prime are per unit invariant length.

## Experiments and further checks

1. **Reference geometry.** Use full-width plates and side boundary data compatible with a linear potential. Check the uniform field and $C'_{\mathrm{ideal}}=\epsilon w/d$. Test a smooth nontrivial harmonic function such as $\sin(kx)\sinh(ky)$ with prescribed outer boundary values on an empty rectangle to measure spatial convergence.
2. **Sparse solve.** Use the five-point negative Laplacian on a uniform grid. Move prescribed values to the right-hand side and eliminate the corresponding unknowns. The remaining connected Dirichlet problem gives a symmetric positive-definite system for [conjugate gradients](https://www.netlib.org/utk/papers/templates/node20.html). Report the actual residual, stopping rule, iteration count and preconditioner choice. Compare with a direct solve on a small grid.
3. **Two estimates.** Integrate surface charge on the positive plate to obtain $Q'_+$. Separately integrate field energy $U'=(\epsilon/2)\int_{\mathrm{dielectric}}|\mathbf E|^2\,dA$. Compare

$$
C'_Q=Q'_+/\Delta V,\qquad C'_U=2U'/(\Delta V)^2.
$$

These formulas use the stated symmetric drive and grounded boundary. The [electrostatic energy identities](https://openstax.org/books/university-physics-volume-2/pages/8-key-equations) also explain why a more general multi-conductor drive needs the potentials and charges of all electrodes.

4. **Fringing.** Sweep $d/w$ at fixed width. Fit the dependence of $C'$ on $d$ in the small-gap regime and test the inverse-gap exponent. Plot $C'/C'_{\mathrm{ideal}}-1$. Expand the grounded enclosure to distinguish edge fringing from enclosure effects.

## Checks and publication

Study solver tolerance, grid spacing and outer boundary distance independently. Preserve physical plate locations under refinement. A sharp strip edge can give a grid-dependent pointwise maximum field. Use integrated quantities and document how the edge is resolved. Agreement of two estimates on a single mesh cannot establish grid convergence.

Publish equipotentials, field lines, surface charge, capacitance against spacing, and residual and mesh-error histories. The [suite guide](../suite.md) links to the matrix-free solver and its convergence contract.
