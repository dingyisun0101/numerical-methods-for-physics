# 09 · Capacitance and fringing fields

[Previous](08-ising.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](10-lennard-jones.md)

**How far does the ideal parallel-plate law survive when the plates have edges?** Estimate capacitance per unit length from two observables and determine where the geometry changes the scaling.

## Model

Use a two-dimensional cross-section invariant along the third direction. Place two identical thin conducting strips of width $w$ a distance $d$ apart in a homogeneous linear dielectric of permittivity $\epsilon$. Center them symmetrically in a grounded rectangle. Drive the strips at $+\Delta V/2$ and $-\Delta V/2$. The dielectric has no free volume charge.

$$
\nabla^2\phi=0,\qquad \mathbf E=-\nabla\phi,\qquad
\sigma_f=\epsilon\mathbf E\cdot\mathbf n .
$$

Here $\mathbf n$ points out of a conductor into the dielectric. Integrate both exposed faces of each strip. With symmetry, the conductor charges per unit length are equal and opposite. Quantities marked with a prime are per unit invariant length.

## Planned studies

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

Publish equipotentials, field lines, surface charge, capacitance against spacing, and residual and mesh-error histories. The [suite roadmap](../suite.md) distinguishes the small direct reference from the planned sparse solver.
