# Numerical Methods for Physics

This repository demonstrates **how to use Wishbone with Scientific Workflow** to run reproducible physics experiments. Ten models turn familiar questions into executable examples. Measure a spring’s period, infer Kepler’s third law from numerical orbits or estimate critical exponents from finite Ising lattices.

[Wishbone](docs/suite.md) supplies typed calculations, linear solvers, Fourier transforms, stencils and indexed random draws. Wishbone Physics supplies thermal bath coefficients. [Scientific Workflow](https://github.com/dingyisun0101/Scientific-Workflow) resolves the parameter sweeps, supplies resource grants, records observations and gives the analysis access to verified results.

The **11 campaigns** each investigate one scientific question. Their **44 studies** include four oscillator simulations and forty studies using typed calculation results. To build your own example, [follow the oscillator from inputs to fit](docs/workflow-and-campaigns.md). To find a particular API or see what the examples leave out, read the [feature coverage guide](docs/suite.md).

[**Basic usage**](docs/README.md#basic-usage) · [**Advanced usage**](docs/README.md#advanced-usage) · [**Sample data, plots and analysis**](results/README.md) · [CPU and GPU execution](docs/execution.md) · [Measured results and limitations](docs/verification.md)

## Try the harmonic oscillator

Use Linux with Bash, Git, rustup and a C/C++ build toolchain. Run these commands from the repository root. Cargo uses [Rust 1.101.0](rust-toolchain.toml) and the [locked dependencies](Cargo.lock). The first build needs network access for the published crates. This migration checkout uses local source trees at `../Wishbone` and `../worktrees/release/Scientific-Workflow`. See the [dependency policy](docs/suite.md#updating-the-suite) before a release.

```sh
./physics plan harmonic-oscillator --study period-law --limit 3
./physics check harmonic-oscillator
./physics run harmonic-oscillator
```

The [preview](docs/workflow-and-campaigns.md#preview-the-effective-inputs)
shows selected inputs without running a model. The linked check validates
the models and their dependencies. Both work without a GPU.

The default run requires an NVIDIA GPU and [CUDA libraries](docs/execution.md). For a CPU reference, append `--cpu`. The command builds the runner, simulates the oscillator, checks convergence and stability, fits the period law and saves the plots and numbers. Open the printed **`runs/results/<run-id>/index.html`** in a browser. Keep that directory together. It includes `answers.json`, an SVG figure for each study or replicate, CSV tables of measurements and samples, and JSON summaries with parameters, fits and execution details. Each new run gets its own directory.

All ten models take their numerical precision from the Workflow study. For a quick experiment run `./physics run coupled-chain --quick --precision f32`. The default uses Wishbone for CPU and CUDA operations. Missing GPU work fails the run. Omitting `--precision` keeps the study's choice, currently `f64` throughout. See [how the study chooses the representation](docs/suite.md#deferred-type-manifestation) and [what changes at single precision](docs/execution.md#choose-precision).

Workflow pauses when the workspace filesystem reaches 95% usage. To run on a different drive, use `PHYSICS_OUTPUT=/path/with/space ./physics run harmonic-oscillator`.

## Read the algorithm

Start with the oscillator’s [Euler step](cases/basic/01-harmonic-oscillator/src/algorithm.rs). The only difference between the methods is the velocity used to advance position.

Given a velocity and a kick, native Rust computes the new velocity in one expression.

```rust
let velocity = 0.25_f64;
let kick = 0.125_f64;
let next = velocity - kick;
```

The corresponding Wishbone step selects the scalar width and stores the result in a new object.

```rust
use wishbone::prelude::*;
let velocity = scalar!(Real, F64, 0.25);
let kick = scalar!(Real, F64, 0.125);
let next = (&velocity).result_in(NEW_OBJ).scalar_subtraction(&kick)?.finish();
```

Each case keeps the numerical method in `algorithm.rs`, its inputs in [`model.rs`](cases/basic/01-harmonic-oscillator/src/model.rs) and the choice of real representation and execution setup in [`simulation.rs`](cases/basic/01-harmonic-oscillator/src/simulation.rs). Each `analysis.rs` owns the estimates for that investigation. The [basic](cases/basic/README.md) and [advanced](cases/advanced/README.md) indexes link to all three stages.

For a many-particle example, follow the [Brownian ensembles](cases/advanced/06-brownian-motion/algorithm.rs). Position, thermal velocity and cold-start velocity live on one particle axis. A dot product computes the velocity correlation. The [study](cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/crossover/wf_configs/study.json) states the question, which inputs vary and how to interpret the estimate. See [choosing mathematical objects](docs/suite.md#choosing-mathematical-objects) for the same approach across all ten cases.

## Try a typed calculation

```sh
./physics run capacitor --study uniform --quick
```

The [capacitor solver](cases/basic/09-capacitor/algorithm.rs) returns a solution with residual and capacitance diagnostics. Its [analysis](runner/src/studies.rs) reads a verified result for each sweep member. Compare the charge and energy estimates with the unit-capacitance reference in the study summary. The [suite guide](docs/suite.md) maps each model to the numerical APIs it exercises.

## Run any model

Each command runs the full investigation with required CPU and CUDA work. For smaller systems append `--quick`. Use `--cpu` for a reference run. Every model checks its own recurring GPU operations, from spring forces to wave propagation. Each trajectory reports the operation counts and their scientific meaning. The largest campaigns produce hundreds of megabytes of tables and several gigabytes of archived data and workspace files. See the [execution guide](docs/execution.md) for NVRTC, cuFFT and resource settings.

Choose a group by the programming technique you want to learn. Both groups support full and `--quick` runs. The case numbers are stable identifiers.

### Basic usage

[Browse the basic cases](cases/basic/README.md) · [See their results](results/README.md#basic-usage)

Start with the oscillator to see how a study calls a model and records a trajectory. Each subsequent example introduces a numerical technique you can use in your own solver.

| Model | One command | Default scale |
| --- | --- | --- |
| [`harmonic-oscillator`](docs/cases/01-harmonic-oscillator.md) | `./physics run harmonic-oscillator` | 144 trajectories for the period fit across six masses, six spring constants, two time steps and two methods |
| [`kepler`](docs/cases/07-kepler.md) | `./physics run kepler` | 45 orbits for the period fit and 48,000 integration steps for the ellipse |
| [`heat-equation`](docs/cases/03-heat-equation.md) | `./physics run heat-equation` | 1,024 sites, twelve relaxation modes and three pulse domains |
| [`quantum-wells`](docs/cases/05-quantum-wells.md) | `./physics run quantum-wells` | Up to 511 interior points, with 18,000 steps for the splitting scan |
| [`capacitor`](docs/cases/09-capacitor.md) | `./physics run capacitor` | Up to 512 intervals on each axis, with nine gaps on the 384-interval plate grid |

### Advanced usage

[Browse the advanced cases](cases/advanced/README.md) · [See their results](results/README.md#advanced-usage)

Combine several capabilities in one investigation, from batched updates and device placement to replicated experiments and independent checks.

| Model | One command | Default scale |
| --- | --- | --- |
| [`coupled-chain`](docs/cases/02-coupled-chain.md) | `./physics run coupled-chain` | 128 pulse origins in one batch, up to 256 sites and 6,144 steps in the dispersion study |
| [`quantum-tunneling`](docs/cases/04-quantum-tunneling.md) | `./physics run quantum-tunneling` | 32,768 sites for the barrier run and 131,072 for the free phase check |
| [`brownian-motion`](docs/cases/06-brownian-motion.md) | `./physics run brownian-motion` | Three crossover replicates with 65,536 particles in each of two ensembles |
| [`ising`](docs/cases/08-ising.md) | `./physics run ising` | 252 zero-field chains up to 64 × 64, with 4,000 warmup and 10,000 recorded sweeps per chain |
| [`lennard-jones`](docs/cases/10-lennard-jones.md) | `./physics run lennard-jones` | 343 particles per state with three seeds for each pressure estimate, and 216 or 512 particles for transport |

Nine models have a single scientific objective. The fluid has two independent objectives, each with its own report. Select either by name. Use `check` to inspect the plan and `--study` to isolate a single calculation and its analysis.

```sh
./physics run lennard-jones self-diffusion
./physics check ising
./physics run ising --study scaling
./physics run quantum-tunneling --study free-spectrum --require-mixed
```

[![Binder crossings and finite-size susceptibility peaks measured in the Ising scaling study.](results/advanced/08-ising/scaling.svg)](docs/verification.md)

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
