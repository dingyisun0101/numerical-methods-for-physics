# 07 · Kepler orbits

[Previous](01-harmonic-oscillator.md) · [Basic usage](../README.md#basic-usage) · [Sample results](../../results/basic/07-kepler/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](03-heat-equation.md)

**Can a collection of trajectories recover all three of Kepler's laws?** Infer the period law and gravitational parameter from the data. Track the slow rotation of a numerical ellipse as a separate integration error.

## Run the experiments

```sh
./physics run kepler
```

45 orbits for the period fit and 48,000 integration steps for the ellipse. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[orbital-laws](../../cases/basic/07-kepler/campaigns/orbital-laws/campaign.json)** · How accurately does a numerical orbit recover Kepler’s laws?

Study inputs include [`ellipse`](../../cases/basic/07-kepler/campaigns/orbital-laws/studies/ellipse/wf_configs/parameters.json), [`integrators`](../../cases/basic/07-kepler/campaigns/orbital-laws/studies/integrators/wf_configs/parameters.json), [`periods`](../../cases/basic/07-kepler/campaigns/orbital-laws/studies/periods/wf_configs/parameters.json).

[Core algorithm](../../cases/basic/07-kepler/algorithm.rs) · [Simulation](../../cases/basic/07-kepler/simulation.rs) · [Settings](../../cases/basic/07-kepler/model.rs) · [Analysis](../../cases/basic/07-kepler/analysis.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

The case supplies the acceleration to `Motion::kick` and passes the resulting
velocity to `Motion::drift`. In the orbit fit it constructs the five normal equations
and chooses the pivot threshold. Math solves that system with
[`Matrix::solve`](https://github.com/dingyisun0101/staged-math/blob/v0.8.0/src/calculus.rs).
The ellipticity check and conversion to orbital elements belong to the case.

The reduced gravitational parameter is one. The ellipse fit has a free center and orientation. Compare `focus_offset`, `turning_axis` and `area_rate_error` with the trajectory. The period fit uses interpolated periapses, measured axes and Verlet trajectories. Circular controls omit the periapsis diagnostics. The integration study uses the same number of steps at each resolution, so its final times differ.

![The trajectory follows an ellipse. The numerical energy changes most near periapsis.](../figures/07-kepler.svg)

*Compact CPU result from the `ellipse` study in reduced units.*

## Model

In the center-of-mass reduction of two Newtonian point masses, the planar relative position obeys

$$
\ddot{\mathbf r}=-\frac{\mu\mathbf r}{|\mathbf r|^3},\qquad \mu=G(m_1+m_2).
$$

For semimajor axis $a>0$ and eccentricity $0<e<1$, start at periapsis with $\mathbf r=(a(1-e),0)$ and $\mathbf v=(0,\sqrt{\mu(1+e)/(a(1-e))})$. The initial dimensionless case uses $\mu=a=1$ and $e=0.6$. Exclude collisions, softening and external perturbations. Use a circular orbit separately to check the speed.

The [orbital model](../../cases/basic/07-kepler/algorithm.rs) supplies the inward vector acceleration. The suite supplies [signed kick and drift maps](https://github.com/dingyisun0101/staged-physics/blob/v0.6.0/src/mechanics.rs). Compare velocity-first Euler with fixed-step [velocity Verlet](https://www.unige.ch/~hairer/preprints/icm.pdf#page=6). For Verlet apply a half kick at the old position, drift for the full step, recompute acceleration and kick for the other half step.

## Experiments and further checks

1. **First law.** Fit an ellipse to sampled positions, allowing its center and orientation to vary. Compare the fitted focus with the force center. Estimate $a$ and $e$ from the fit and check them against the turning radii.
2. **Second law.** Measure swept areas over equal time intervals by adding signed triangle areas. Compare the areal rates near periapsis and apoapsis and test against half the specific angular momentum. Refine the recording cadence to separate polygon error from integration error.
3. **Third law.** Vary $a$ and $e$ independently at fixed $\mu$. Locate successive periapses with interpolation and measure the elapsed periods $P$. Fit a free power law $P\propto a^p$ against measured axes. Check $p=3/2$ and infer $\mu$ separately from $4\pi^2a^3/P^2$. The [Newtonian reference](https://www.physics.hmc.edu/~saeta/courses/p111/uploads/Y2011/HSChapter6.pdf#page=23) predicts no residual dependence on eccentricity.
4. **Long-time fidelity.** Record the periapsis angle per revolution, closure error, angular momentum and specific energy. Test increasingly eccentric orbits under step refinement. Reverse the velocities after a fixed time and evolve for the same duration. Compare the final position and reversed velocity to the initial state.

## Checks and publication

Check the specific energy $-\mu/(2a)$ and angular momentum magnitude $\sqrt{\mu a(1-e^2)}$. Expect first-order state convergence for the Euler variant and second order for Verlet at fixed time away from collisions. A nearly circular orbit has an ill-defined periapsis direction. Exclude it from precession fits.

Publish fitted ellipses, equal-time sectors, the period-law fit and residuals, and artificial precession versus step size. Use time windows fixed independently of measured orbital closure to avoid selecting favorable endpoints.
