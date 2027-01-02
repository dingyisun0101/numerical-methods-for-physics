# Project guide

[Repository home](../README.md) · [Sample data, plots and analysis](../results/README.md) · [Campaigns](workflow-and-campaigns.md) · [Execution](execution.md) · [Suite capabilities](suite.md)

These examples teach **Wishbone and Scientific Workflow** through experiments with checkable outcomes. The model owns the equations and evolving state. A Workflow study defines which runs and measurements one analysis needs. A campaign brings together the evidence for one scientific objective.

## Start with a feature

| I want to learn how to… | Start here | What to inspect |
| --- | --- | --- |
| Read an update without the runtime setup | [Euler step](../cases/basic/01-harmonic-oscillator/src/algorithm.rs) | Trace the new velocity through each drift choice, then find the [named state and observation](../cases/basic/01-harmonic-oscillator/src/simulation.rs) |
| Turn a physical model into a Workflow study | [Oscillator walkthrough](workflow-and-campaigns.md) | Follow a sweep through the model, recording schedule, fit and saved report |
| Choose the right scientific object | [Axes, vectors, matrices and samples](suite.md#choosing-mathematical-objects) | Check how a dot product identifies particles and how integration weights determine probability |
| Choose precision at simulation time | [Workflow precision](execution.md#choose-precision) | Follow the study setting through [deferred type manifestation](suite.md#deferred-type-manifestation) to the reported values |
| Return a typed calculation result | [Capacitor](cases/09-capacitor.md) | Follow the residual and two capacitance estimates through the [result reader](../runner/src/studies.rs) |
| Build and reuse a numerical update | [Coupled chain](../cases/advanced/02-coupled-chain/algorithm.rs) | Prepare the spring model once per trajectory, advance it repeatedly and observe positions |
| Save a numerical state and verify a restart | [Oscillator checkpoint](cases/01-harmonic-oscillator.md#checkpoint-control) | Compare the continuous and restored trajectories starting at step 200 |
| Reuse prior work in a new study run | [Task reuse](execution.md#reuse-completed-tasks) | Give Workflow a source run ID and inspect which tasks it reused |
| Repeat a graph with two independent analyses | [Brownian motion](cases/06-brownian-motion.md) | Track a shared calculation result through both estimates in each replicate |
| Check whether numerical work reached CUDA | [Heat diffusion](cases/03-heat-equation.md), [coupled chain](cases/02-coupled-chain.md) or [quantum tunneling](cases/04-quantum-tunneling.md) | Check provider, placement and confirmed steps using the [execution guide](execution.md) |
| Combine independent random trials in one fit | [Ising scaling](cases/08-ising.md) | Match the swept sizes, temperatures and seeds to the Binder crossings and uncertainty estimates |
| Use individual algorithms in an existing solver | [Capacitor](../cases/basic/09-capacitor/algorithm.rs) and [fluid](../cases/advanced/10-lennard-jones/algorithm.rs) | Supply a stencil to conjugate gradients or compose a Verlet step from kicks, drift and periodic pair forces |

The [feature coverage guide](suite.md) maps every case to the APIs it calls and identifies missing examples. The [verification report](verification.md) separates numerical agreement from scientific accuracy.

## Ten models and eleven scientific objectives

Run `./physics run MODEL` from the repository root for required CPU and GPU execution. Append `--cpu` for a CPU reference. The [command table](../README.md) lists the model names and default sizes. Each campaign investigates one physical question and saves a report with all supporting studies. The fluid has separate pressure and diffusion campaigns.

Choose a group by the programming technique you want to learn. Both groups support full and `--quick` runs. The case numbers are stable identifiers. Browse the [basic](../cases/basic/README.md) or [advanced](../cases/advanced/README.md) source directories to find the corresponding inputs and model code.

## Basic usage

Start with the oscillator to see where the model hands measurements to Workflow. Each subsequent example introduces a numerical technique you can use in your own solver.

| Project | Main numerical choice | What to recover from the data |
| --- | --- | --- |
| [01 · Harmonic oscillator](cases/01-harmonic-oscillator.md) | Forward and symplectic Euler | How the period depends on mass and stiffness |
| [07 · Kepler orbits](cases/07-kepler.md) | Symplectic Euler and velocity Verlet | Three orbital laws and the gravitational parameter |
| [03 · Heat equation](cases/03-heat-equation.md) | A forward Euler site rule and two Fourier integrators | Thermal diffusivity and the dynamic exponent |
| [05 · Quantum wells](cases/05-quantum-wells.md) | Hermitian eigenproblem and independent time evolution | Energy scaling and tunnel splitting |
| [09 · Capacitor](cases/09-capacitor.md) | Finite differences and conjugate gradients | Capacitance per unit length and the effect of fringing |

## Advanced usage

Combine several capabilities in one investigation, from batched updates and device placement to replicated experiments and independent checks.

| Project | Main numerical choice | What to recover from the data |
| --- | --- | --- |
| [02 · Coupled chain](cases/02-coupled-chain.md) | Named site updates on CPU and CUDA, eigensystems and Fourier analysis | Dispersion, sound speed and group velocity |
| [04 · Quantum tunneling](cases/04-quantum-tunneling.md) | Split-operator propagation | Transmission and its attenuation with barrier width |
| [06 · Brownian motion](cases/06-brownian-motion.md) | Replicated Langevin ensembles and two analysis branches | Relaxation time, transport exponents and diffusion coefficient |
| [08 · Ising magnet](cases/08-ising.md) | Metropolis sampling and finite-size scaling | Critical temperature and six static critical exponents |
| [10 · Lennard-Jones fluid](cases/10-lennard-jones.md) | Molecular dynamics and periodic cell lists | Structure, pressure and self-diffusion |

## What each project should publish

1. **Model and method.** State the physical assumptions, units, initial and boundary conditions, measured quantities and numerical update order. Identify approximations and failure modes.
2. **Demonstration.** Give a small example, a labeled figure and a prediction a reader can check by hand.
3. **Validation.** Provide an independent reference and an error table. Vary the time step, spatial resolution, volume or sampling budget as appropriate. Explain which error each comparison isolates.
4. **Investigation.** Fit at least one physical law or parameter. Leave the target free in the fit. Report the fitting interval, residuals, uncertainties or numerical error estimates, and sensitivity to analysis choices. Label any estimate conditioned on a known result.
5. **Reproduction material.** Publish the study and campaign inputs, software revisions, precision, seeds where applicable, recorded observables, analysis procedure, machine-readable estimates and figures with units. Keep raw data distinguishable from processed products.
6. **Execution evidence.** For every model, compare matched CPU and mixed results and verify its [stage-specific counts](execution.md#check-for-numerical-gpu-work). Keep timing and scaling studies separate from scientific validation.

A result can be inconclusive. If a fit depends strongly on a cutoff or an uncertainty estimate never stabilizes, include that evidence and describe what remains unresolved.

## Connections across projects

| Question | Projects | Comparison |
| --- | --- | --- |
| What survives a change of time evolution? | 02, 03, 04, 05 | Start with the [same spatial mode](ring-modes.md), then change the boundary conditions in the quantum well. |
| Can an accurate-looking orbit still be wrong? | 01, 07, 10 | Compare energy error with phase error, orbital precession and transport estimates. |
| Where does diffusion come from? | 03, 06, 10 | Compare mode relaxation, random forcing and deterministic collisions. Thermal diffusivity and particle self-diffusion describe different observables. |
| Which power laws survive refinement? | 01, 03, 06, 07, 08 | Compare fitted slopes as you vary grid resolution, fit interval or system size. |
| How do equilibrium fluctuations predict response? | 06, 08, 10 | Compare velocity correlations, magnetic susceptibility and transport. |
| What do boundaries change? | 03, 05, 09 | Compare periodic, hard-wall and fixed-potential operators. |

## Where to go next

Each case runs independently. For a progression, follow the [oscillator](cases/01-harmonic-oscillator.md) with the [chain](cases/02-coupled-chain.md) to replace a single spring with a batch of coupled systems. Follow [heat diffusion](cases/03-heat-equation.md) with [Brownian motion](cases/06-brownian-motion.md) to compare deterministic field evolution with a stochastic ensemble. The [campaign guide](workflow-and-campaigns.md) shows how to turn either calculation into a complete investigation.
