# 01 · Harmonic oscillator

[Basic usage](../README.md#basic-usage) · [Sample results](../../results/basic/01-harmonic-oscillator/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](07-kepler.md)

**How accurately can you measure a period when the integrator changes the orbit?** Fit the dependence of the period on both mass and stiffness. Then examine a method that gets the early oscillations nearly right while steadily adding energy.

![Forward Euler spirals outwards and gains energy, while symplectic Euler stays near the initial orbit.](../figures/01-harmonic-oscillator.svg)

*Compact CPU result from the `phase` study in reduced units.*

## Model

A mass $m>0$ moves along a line with displacement $q$ from the equilibrium position of a spring of stiffness $k>0$. With no damping or driving,

$$
\dot q=v,\qquad \dot v=-\omega^2 q,\qquad \omega=\sqrt{k/m},\qquad E=(mv^2+kq^2)/2.
$$

Start at $q(0)=A$, $v(0)=0$. The exact trajectory is $q=A\cos(\omega t)$ and $v=-A\omega\sin(\omega t)$. A first dimensionless example uses $m=k=1$, $A=0.1$, spring rest length 1 and a rigid anchor at the origin. The actual mass position is the rest length plus $q$. Keep the mass on one side of the anchor throughout the radial-spring experiment. The model checks the separation bound before each transition and evaluates acceleration with `SpringMass` after checking mass and stiffness.

[Core algorithm](../../cases/basic/01-harmonic-oscillator/src/algorithm.rs) · [Simulation](../../cases/basic/01-harmonic-oscillator/src/simulation.rs) · [Physical inputs](../../cases/basic/01-harmonic-oscillator/src/model.rs) · [Analysis](../../cases/basic/01-harmonic-oscillator/src/analysis.rs)

The case checks that the two Euler methods use matching controls and
that both step sizes cover the same mass and stiffness grid. The
[report adapter](../../runner/src/report.rs) reads the selected recordings
and passes just the parameters and measured diagnostics to the fit.

Read `advance` first. Both methods apply the same velocity kick. Follow the `drift` variable to see which velocity enters the position update. In `simulation.rs`, `Phase` names the two coordinates and `Dynamics` holds fixed coefficients. The simulation couples them to the step and the observation function after Workflow has selected a precision. The checkpoint stores position first and velocity second.

## Checkpoint control

Run `./physics run harmonic-oscillator --study phase` to compare two integrators. For each method the [Workflow adapter](../../runner/src/oscillator.rs) serializes the [model state](../../cases/basic/01-harmonic-oscillator/src/simulation.rs) at step 200 of 400. It restores a second oscillator from those bytes, checks the starting state and advances both instances. The calculation fails if the iteration or the bits of the time, displacement, velocity or energy differ.

Look for 200 verified restart steps per method in `answers.json`. Each series in `phase-summary.json` retains the state under `conditions.restart.checkpoint`. The report includes a SHA-256 digest of the original bytes and a [comparison key](https://github.com/dingyisun0101/staged-compute/blob/v0.5.3/src/portable/format.rs) for exact state comparisons across CPU providers. Restore from the original checkpoint. A changed parameter or revision invalidates the checkpoint. This example tests continuation inside a running study. It does not automatically recover a terminated worker. See [task reuse](../execution.md#reuse-completed-tasks) for a separate example using the Workflow archive.

## Run the experiments

Use the [setup instructions](../../README.md) first. The [staged implementation](../../cases/basic/01-harmonic-oscillator/src/simulation.rs) uses the [study precision](../execution.md#choose-precision) and deterministic initial conditions. The recorded clock uses the completed step count and the authored step size. The report evaluates the reference energy on the observed displacement and velocity. Each study varies both integrators. Both set $v_{n+1}=v_n-h\omega^2q_n$. Forward Euler uses $q_{n+1}=q_n+hv_n$. Symplectic Euler uses $v_{n+1}$ in the position update.

```sh
./physics run harmonic-oscillator
```

144 trajectories for the period fit across six masses, six spring constants, two time steps and two methods. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[period-scaling](../../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/campaign.json)** · How does the period depend on mass and spring stiffness, and how reliably can we measure it?

Study inputs include [`phase`](../../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/phase/wf_configs/parameters.json), [`convergence`](../../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/convergence/wf_configs/parameters.json), [`stability`](../../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/stability/wf_configs/parameters.json), [`period-law`](../../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/period-law/wf_configs/parameters.json).

| Study | Trajectories | What changes |
| --- | ---: | --- |
| `phase` | 2 | Integration method at $h=0.05$ through $t=20$ |
| `convergence` | 6 | $h=0.05,0.025,0.0125$ with a matched endpoint at $t=20$ |
| `stability` | 20 | Ten values of $h\omega$ from $0.25$ to $2.5$, each for 40 steps |
| `period-law` | 144 | Independent mass and stiffness sweeps, two step sizes and 2,600 steps per trajectory |

Use `./physics run harmonic-oscillator --study stability` to isolate one study. See [execution](../execution.md) for GPU options. The particle Euler callback executes on CPU.

## Read the experiments

**Orbit and energy.** Compare the curves against the exact ellipse and a constant $E/E_0=1$. Forward Euler gives $E_{n+1}/E_n=1+(h\omega)^2$ in real arithmetic. Velocity-first symplectic Euler preserves $q^2+(v/\omega)^2-hqv$. The radial model checks a conservative displacement bound before stepping and stops if it can reach the anchor.

**Refinement.** Workflow records 1,600 steps for each trajectory. The [analysis](../../cases/basic/01-harmonic-oscillator/src/analysis.rs) takes the first 400, 800 or 1,600 steps to compare at the same time. Fit the slope of the logarithm of $\sqrt{(q-q_{\rm exact})^2+((v-v_{\rm exact})/\omega)^2}$ against $\log h$. Compare the full slope with the two adjacent refinement orders. Both schemes are first order in the state asymptotically. At finite steps energy growth can alter the measured slope. The analysis also reports the range of $E/E_0$ and the unwrapped angle of $(q,-v/\omega)$ relative to $\omega t$.

**Stability.** The [scan](../../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/stability/wf_configs/parameters.json) uses the signed linear displacement equation directly. This prevents an unstable orbit from crossing a radial spring's anchor and changing the force law. The symplectic update matrix has determinant one and trace $2-(h\omega)^2$. Its oscillatory stability interval is $0<h\omega<2$. The figure shows the peak energy ratio over a finite window with a detailed view around the boundary. Phase drift is omitted at and beyond $h\omega=2$.

**Period law.** The [investigation grid](../../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/period-law/wf_configs/parameters.json) varies $m$ and $k$ independently over $0.7,0.8,0.9,1,1.2,1.4$. Interpolate the time of each positive-to-nonpositive crossing linearly. Divide the interval from the first to last crossing by the number of complete cycles. The fit requires at least two complete cycles per trajectory.

Fit $\log P=\log C+p\log m+s\log k$ in dimensionless units, with an unconstrained intercept and two free slopes. For each method compare $h=0.025$ with $h=0.0125$. Test against $p=1/2$, $s=-1/2$ and $C=2\pi$ only after fitting. The two steps sample different elapsed times and may contain different numbers of cycles. The change in the fitted exponents measures sensitivity to this refinement procedure. It does not give a statistical confidence interval.

## Find the results

Each study produces four files under `runs/results/<run-id>/`. All quantities use the dimensionless units above. The `series` column indexes the summary array starting at zero.

| Suffix | Contents |
| --- | --- |
| `-figure.svg` | Two labeled panels for the selected study |
| `-metrics.csv` | One row per trajectory with controls, joint error, energy extrema, phase drift and crossing statistics |
| `-samples.csv` | Selected time series, energy ratios and exact comparison values through the analysis endpoint |
| `-summary.json` | Parameters, task IDs, backend counters, diagnostics and any fits, log residuals and refinement differences |

A blank period means that the selected interval contained fewer than two downward crossings. Raw recordings, including the longer convergence traces, remain in the Workflow store. See [Hamiltonian time integration](https://www.phys.ksu.edu/personal/gahs/phys707-prog/Class6.pdf#page=5) for the numerical background.
