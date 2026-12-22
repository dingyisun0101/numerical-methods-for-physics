# Numerical Methods for Physics

How can you recover Kepler's third law from computed orbits? How much of a quantum wave packet tunnels through a barrier? How close can a finite magnet get to the critical exponents of an infinite one?

This collection of ten computational physics projects explores these questions with [staged-compute](https://github.com/dingyisun0101/staged-compute), [staged-math](https://github.com/dingyisun0101/staged-math), [staged-physics](https://github.com/dingyisun0101/staged-physics) and [Scientific Workflow](https://github.com/dingyisun0101/Scientific-Workflow). Each project asks you to **estimate a physical law or parameter from numerical observations**, then test the estimate against an independent prediction.

**Ten runnable models, 30 campaigns and 44 studies.** Start with [the oscillator](docs/cases/01-harmonic-oscillator.md) for a quick experiment or [the Ising magnet](docs/cases/08-ising.md) for finite-size scaling. See [measured results and limitations](docs/verification.md) for the CPU and CUDA checks.

[**Browse all ten projects**](docs/README.md) · [Study and campaign design](docs/workflow-and-campaigns.md) · [CPU and GPU execution](docs/execution.md) · [Suite capabilities](docs/suite.md)

## Try the harmonic oscillator

Use Linux with Bash, Git, rustup and a C/C++ build toolchain. Run these commands from the repository root. Cargo uses [Rust 1.100.1](rust-toolchain.toml) and the [locked dependencies](Cargo.lock). The first build needs network access for the published crates and CubeCL's LLVM bundle. No sibling checkouts or Python environment are needed.

```sh
./physics check harmonic-oscillator
./physics run harmonic-oscillator
./physics run harmonic-oscillator validation --study convergence
./physics run harmonic-oscillator investigation
```

The default demonstration compares forward and symplectic Euler. Look in `runs/results/<run-id>/` for the phase portrait and energy plot, then try the validation and period fits. Use `check` to validate inputs without running a simulation. Add `--gpu` for optional mixed execution. See the [execution guide](docs/execution.md) for device discovery, strict selection and verification.

## Try a different system

```sh
./physics run ising
./physics check ising investigation
./physics run ising investigation --study scaling
./physics run quantum-tunneling validation --study free-spectrum --require-gpu
```

Each model has a demonstration, validation and investigation campaign. A campaign runs its studies in order. Use `--study` for a single independent question. The Ising scaling study fits exponents across 140 chains. Its companion `field` study estimates the field response at three temperatures.

`--gpu` enables automatic CPU/CUDA placement. `--require-gpu` also requires a working device. Read `gpu_launches` in the summary to see whether the numerical calculation used it. For the Fourier example, see the [cuFFT setup](docs/execution.md). All scientific dependencies come from [versioned crates](docs/suite.md).

[![Binder crossings and finite-size susceptibility peaks measured in the Ising scaling study.](docs/figures/08-ising.svg)](docs/verification.md)

## One spatial pattern, three experiments

Put the same Fourier mode on a ring of masses, a conducting ring and a ring carrying a quantum wave. The spatial operator is identical. Changing the evolution equation changes what you can measure.

[![Analytical responses of a single mode. The spring displacement oscillates, the temperature contrast decays and the quantum amplitude moves clockwise around a unit circle.](docs/figures/ring-modes.svg)](docs/ring-modes.md)

The [ring comparison](docs/ring-modes.md) derives all three curves and shows how to separate the error in a time step from the error in a spatial grid.

## Choose a starting point

- **Classical mechanics** — [Measure the period of a spring](docs/cases/01-harmonic-oscillator.md), then [infer the period of a planetary orbit](docs/cases/07-kepler.md).
- **Waves and quantum mechanics** — [Recover a dispersion curve](docs/cases/02-coupled-chain.md), [measure barrier transmission](docs/cases/04-quantum-tunneling.md) and [predict a tunneling period from two energy levels](docs/cases/05-quantum-wells.md).
- **Transport** — Follow diffusion from a [temperature field](docs/cases/03-heat-equation.md) to a [Brownian particle](docs/cases/06-brownian-motion.md) and an [interacting fluid](docs/cases/10-lennard-jones.md).
- **Statistical mechanics** — [Estimate the critical temperature and critical exponents of the Ising model](docs/cases/08-ising.md).
- **Electrostatics** — [Measure the capacitance of finite plates](docs/cases/09-capacitor.md) from both charge and stored energy.
