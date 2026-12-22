# Numerical Methods for Physics

How can you recover Kepler's third law from computed orbits? How much of a quantum wave packet tunnels through a barrier? How close can a finite magnet get to the critical exponents of an infinite one?

This collection of ten computational physics projects explores these questions with [staged-compute](https://github.com/dingyisun0101/staged-compute), [staged-math](https://github.com/dingyisun0101/staged-math), [staged-physics](https://github.com/dingyisun0101/staged-physics) and [Scientific Workflow](https://github.com/dingyisun0101/Scientific-Workflow). Each project asks you to **estimate a physical law or parameter from numerical observations**, then test the estimate against an independent prediction.

**Ten runnable models, 11 campaigns and 44 studies.** Start with [the oscillator](docs/cases/01-harmonic-oscillator.md) to measure a period law or [the Ising magnet](docs/cases/08-ising.md) for finite-size scaling. See [measured results and limitations](docs/verification.md) for the CPU and CUDA checks.

[**Browse all ten projects**](docs/README.md) · [Study and campaign design](docs/workflow-and-campaigns.md) · [CPU and GPU execution](docs/execution.md) · [Suite capabilities](docs/suite.md)

## Try the harmonic oscillator

Use Linux with Bash, Git, rustup and a C/C++ build toolchain. Run these commands from the repository root. Cargo uses [Rust 1.100.1](rust-toolchain.toml) and the [locked dependencies](Cargo.lock). The first build needs network access for the published crates and CubeCL's LLVM bundle. No sibling checkouts or Python environment are needed.

```sh
./physics run harmonic-oscillator
```

This one command builds the runner, simulates the oscillator, checks convergence and stability, fits the period law and saves the plots and numbers. Open the printed **`runs/results/<run-id>/index.html`** in a browser. Keep that directory together. It includes `answers.json`, one SVG figure per study, CSV tables of measurements and samples, and JSON summaries with parameters, fits and execution details. Each new run gets its own directory.

## Run any model

Each command runs the full investigation on CPU. For smaller systems, append `--quick`. Append `--gpu` to enable automatic CUDA placement or `--require-gpu` to require successful GPU initialization. The report counts actual numerical launches. The largest campaigns produce hundreds of megabytes of tables and several gigabytes of archived data and workspace files. See the [execution guide](docs/execution.md) for cuFFT and resource settings.

| Model | One command | Default scale |
| --- | --- | --- |
| [`harmonic-oscillator`](docs/cases/01-harmonic-oscillator.md) | `./physics run harmonic-oscillator` | 144 trajectories for the period fit across six masses, six spring constants, two time steps and two methods |
| [`coupled-chain`](docs/cases/02-coupled-chain.md) | `./physics run coupled-chain` | Up to 256 lattice sites and 6,144 integration steps |
| [`heat-equation`](docs/cases/03-heat-equation.md) | `./physics run heat-equation` | 1,024 sites, twelve relaxation modes and three pulse domains |
| [`quantum-tunneling`](docs/cases/04-quantum-tunneling.md) | `./physics run quantum-tunneling` | 32,768 sites for the barrier run and 131,072 for the free phase check |
| [`quantum-wells`](docs/cases/05-quantum-wells.md) | `./physics run quantum-wells` | Up to 511 interior points, with 18,000 steps for the splitting scan |
| [`brownian-motion`](docs/cases/06-brownian-motion.md) | `./physics run brownian-motion` | 65,536 particles in each of two ensembles for the crossover measurement |
| [`kepler`](docs/cases/07-kepler.md) | `./physics run kepler` | 45 orbits for the period fit and 48,000 integration steps for the ellipse |
| [`ising`](docs/cases/08-ising.md) | `./physics run ising` | 252 zero-field chains up to 64 × 64, with 4,000 warmup and 10,000 recorded sweeps per chain |
| [`capacitor`](docs/cases/09-capacitor.md) | `./physics run capacitor` | Up to 512 intervals on each axis, with nine gaps on the 384-interval plate grid |
| [`lennard-jones`](docs/cases/10-lennard-jones.md) | `./physics run lennard-jones` | 343 particles per state with three seeds for each pressure estimate, and 216 or 512 particles for transport |

Nine models have a single scientific objective. The fluid has two independent objectives, each with its own report. Select either by name. Use `check` to inspect the plan and `--study` to isolate a single calculation and its analysis.

```sh
./physics run lennard-jones self-diffusion
./physics check ising
./physics run ising --study scaling
./physics run quantum-tunneling --study free-spectrum --require-gpu
```

[![Binder crossings and finite-size susceptibility peaks measured in the Ising scaling study.](docs/figures/full-ising.svg)](docs/verification.md)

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
