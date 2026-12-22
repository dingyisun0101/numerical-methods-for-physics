# Project guide

[Repository home](../README.md) · [Campaigns](workflow-and-campaigns.md) · [Execution](execution.md) · [Suite capabilities](suite.md)

Each project starts with a phenomenon and ends with a measurement. A successful fit gives an estimate from computed data, a range over which the estimate is reliable, and a check against a prediction. Every project includes a model, study inputs and Rust analysis. The guides separate the supplied runs from further checks a reader can perform. The [verification report](verification.md) records measurements on one machine. Some investigations need more resolution or independent samples before their conclusions can be generalized.

## Ten models and eleven scientific objectives

Run `./physics run MODEL` from the repository root. The [command table](../README.md) lists the model names and default sizes. Each campaign investigates one physical question and saves a report with all supporting studies. The fluid has separate pressure and diffusion campaigns.

| Project | Main numerical choice | What to recover from the data |
| --- | --- | --- |
| [01 · Harmonic oscillator](cases/01-harmonic-oscillator.md) | Forward and symplectic Euler | How the period depends on mass and stiffness |
| [02 · Coupled chain](cases/02-coupled-chain.md) | Matrix evolution, eigensystems and Fourier analysis | Dispersion, sound speed and group velocity |
| [03 · Heat equation](cases/03-heat-equation.md) | Explicit, implicit and Fourier evolution | Thermal diffusivity and the dynamic exponent |
| [04 · Quantum tunneling](cases/04-quantum-tunneling.md) | Split-operator propagation | Transmission and its attenuation with barrier width |
| [05 · Quantum wells](cases/05-quantum-wells.md) | Hermitian eigenproblem and independent time evolution | Energy scaling and tunnel splitting |
| [06 · Brownian motion](cases/06-brownian-motion.md) | Stochastic velocity updates and displacement integration | Relaxation time, transport exponents and diffusion coefficient |
| [07 · Kepler orbits](cases/07-kepler.md) | Symplectic Euler and velocity Verlet | Three orbital laws and the gravitational parameter |
| [08 · Ising magnet](cases/08-ising.md) | Metropolis sampling and finite-size scaling | Critical temperature and six static critical exponents |
| [09 · Capacitor](cases/09-capacitor.md) | Finite differences and conjugate gradients | Capacitance per unit length and the effect of fringing |
| [10 · Lennard-Jones fluid](cases/10-lennard-jones.md) | Molecular dynamics and periodic cell lists | Structure, pressure and self-diffusion |

## What each project should publish

1. **Model and method.** State the physical assumptions, units, initial and boundary conditions, measured quantities and numerical update order. Identify approximations and failure modes.
2. **Demonstration.** Give a small example, a labeled figure and a prediction a reader can check by hand.
3. **Validation.** Provide an independent reference and an error table. Vary the time step, spatial resolution, volume or sampling budget as appropriate. Explain which error each comparison isolates.
4. **Investigation.** Fit at least one physical law or parameter. Leave the target free in the fit. Report the fitting interval, residuals, uncertainties or numerical error estimates, and sensitivity to analysis choices. Label any estimate conditioned on a known result.
5. **Reproduction material.** Publish the study and campaign inputs, software revisions, precision, seeds where applicable, recorded observables, analysis procedure, machine-readable estimates and figures with units. Keep raw data distinguishable from processed products.
6. **Execution evidence.** For accelerated cases, compare matched CPU and mixed results and record actual placement. Keep timing and scaling studies separate from scientific validation.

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

## Dependencies between lessons

The first four projects share a compact set of time-stepping and spectral tests. Projects 05–06 introduce stationary and stochastic problems. Projects 07–08 add composed integrators and a sequential sampling rule. Projects 09–10 use the [sparse solver and periodic interaction extensions](suite.md). This order describes development dependencies. Readers can start with any model.
