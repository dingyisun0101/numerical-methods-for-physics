# Feature coverage across the staged-science suite and Scientific Workflow

[Project guide](README.md) · [Campaigns](workflow-and-campaigns.md) · [Execution](execution.md) · [Verification](verification.md)

**The ten cases cover the path from a model to a reproducible experiment.** You can follow a model from declaration and initialization through numerical updates, a Workflow parameter sweep, recorded observations, a fitted result and a portable report. Start with the [oscillator walkthrough](workflow-and-campaigns.md). For CUDA examples, see [batched springs](cases/02-coupled-chain.md) and [quantum tunneling](cases/04-quantum-tunneling.md). For a branching Workflow graph, see [Brownian motion](cases/06-brownian-motion.md).

This guide counts a feature as demonstrated when a supplied study uses it and a reader can trace its effect in code or output. A Cargo feature can enable an API that no case calls. The audit covers the application-facing capabilities in the releases below. Backend implementation details and every possible numeric type or storage layout are outside its scope.

## Packages and responsibilities

The [workspace manifest](../Cargo.toml) pins the three direct scientific dependencies. [Cargo.lock](../Cargo.lock) records registry sources and checksums for the full dependency tree. Only the project's own model and runner crates use workspace paths.

| Published package | Role in a run |
| --- | --- |
| [scientific-workflow 0.19.0](https://crates.io/crates/scientific-workflow/0.19.0) | Expand studies, control resources, capture inputs, record results and verify artifacts |
| [scientific-workflow-macros 0.2.3](https://crates.io/crates/scientific-workflow-macros/0.2.3) | Register model types with the linked Workflow runner |
| [staged-compute 0.2.0](https://crates.io/crates/staged-compute/0.2.0) | Execute within Workflow grants and report device use and transfers through staged-math and staged-physics |
| [staged-cubecl-cpu 0.1.1](https://crates.io/crates/staged-cubecl-cpu/0.1.1) | Internal CPU backend used through staged-compute |
| [staged-math 0.3.0](https://crates.io/crates/staged-math/0.3.0) | Arrays, transforms, eigensystems, indexed randomness, matrix-free iteration and periodic pairs |
| [staged-physics 0.1.0](https://crates.io/crates/staged-physics/0.1.0) | Particle evolution, spring networks, thermostats and shifted-force interactions |

## Which example should I read?

The first link in each row explains the experiment. The second opens the implementation. Some cases build a reusable staged update, while others call one or two algorithms from a solver written in ordinary Rust.

### Basic usage

| Case | Suite APIs to inspect | What the project implements |
| --- | --- | --- |
| [01 · Oscillator](cases/01-harmonic-oscillator.md) | [`Particles`, `SpringNetwork`, `ParticleDynamics` and `Clock`](../cases/basic/01-harmonic-oscillator/src/state.rs) | Anchored and displacement equations, a serialized restart check, stability checks and period fits |
| [07 · Kepler](cases/07-kepler.md) | [`kick` and `drift`](../cases/basic/07-kepler/model.rs) from staged-physics | Inverse-square acceleration, step ordering, conic fit, area rates and periods |
| [03 · Heat](cases/03-heat-equation.md) | [Periodic `Field` and complex Fourier transforms](../cases/basic/03-heat-equation/model.rs) through the shared tensor helper | Explicit stencil, alternating-mode control, discrete Fourier multipliers, decay rates and pulse variance |
| [05 · Wells](cases/05-quantum-wells.md) | [Stationary eigenpairs](../cases/basic/05-quantum-wells/model.rs) from one [Hermitian decomposition](../cases/src/common.rs) | Box Hamiltonian and an independent tridiagonal midpoint solver to check the predicted transfer period |
| [09 · Capacitor](cases/09-capacitor.md) | [`conjugate_gradient` with a matrix-vector callback](../cases/basic/09-capacitor/model.rs) | Fixed-potential constraints, five-point stencil, charge and discrete energy |

### Advanced usage

| Case | Suite APIs to inspect | What the project implements |
| --- | --- | --- |
| [02 · Chain](cases/02-coupled-chain.md) | [`LinearSpringNetwork`](../cases/advanced/02-coupled-chain/model.rs) plus the [eigenvalue and transform helpers](../cases/src/common.rs) | Ring weights, translated pulse batches, dispersion and packet speed estimates |
| [04 · Tunneling](cases/04-quantum-tunneling.md) | [Complex `Tensor`, `UpdatePlan::ordered`, retained factors, in-place products and FFTs](../cases/advanced/04-quantum-tunneling/model.rs) | Potential and kinetic phases, region probabilities, transmission and resonance scans |
| [06 · Brownian motion](cases/06-brownian-motion.md) | [`LangevinThermostat`, particles and indexed random draws](../cases/advanced/06-brownian-motion/model.rs) | Cold and equilibrium ensembles, integration and two diffusion estimates with a replicated window check |
| [08 · Ising](cases/08-ising.md) | [`IndexedRng` draws and the integer `IsingEnergy` observable](../cases/advanced/08-ising/model.rs) | Spin storage, sequential Metropolis sampling, exact enumeration, correlations and exponent fits |
| [10 · Fluid](cases/10-lennard-jones.md) | [`ShiftedLennardJones`, `periodic_forces`, periodic pairs, `kick` and `drift`](../cases/advanced/10-lennard-jones/model.rs) | Verlet ordering, equilibration, radial structure, pressure and self-diffusion |

The [matrix-free solver](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/src/algorithm/iterative.rs), [periodic cell list](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/src/structure/periodic.rs), [pair law and force accumulation](https://github.com/dingyisun0101/staged-physics/blob/f906a6a8632f7331b9152b1e61f3acd76a3d5253/docs/PAIRS.md) and [kick and drift operations](https://github.com/dingyisun0101/staged-physics/blob/f906a6a8632f7331b9152b1e61f3acd76a3d5253/src/evolution/splitting.rs) were added upstream for these examples. They execute on the host.

## What the cases demonstrate together

| Capability | Evidence in this repository | Limit of the example |
| --- | --- | --- |
| Resource ownership and staged execution | The [backend adapter](../runner/src/backend.rs) holds Workflow allocation tokens in an `ExecutionContext`. Cases 01, 02, 03, 04 and 06 prepare, instantiate, execute repeatedly and observe selected objects. Case 08 prepares a single measurement per energy level. | The examples access staged-compute through the higher-level crates. Each trajectory that uses a staged plan prepares its own instance. No example initializes multiple independent trajectories from one prepared plan. |
| CPU and mixed placement | The [launcher](../runner/src/launch.rs) selects the policy. The [full pulse](verification.md#checks-for-the-upgraded-cases) recorded 5,152 launches in case 02. The [earlier full matrix](../results/reference/full.json) recorded 374,880 across case 04’s seven wave-packet studies. | The [placement policy](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/docs/GPU.md) can keep operations on CPU. Count launches for each run. They do not measure speedup. |
| Model registration and recording | [Case 01](../runner/src/oscillator.rs) implements `Simulation` and `RunningSimulation` with separate streams and schedules. [Cases 02–10](../runner/src/studies.rs) share an adapter for one bounded solve per Workflow iteration. | Only the oscillator exposes each physical step to Workflow. The other studies store a diagnostic bundle at the end of a solve. |
| Numerical [checkpoints](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/docs/CHECKPOINTS.md) | The [phase study](cases/01-harmonic-oscillator.md#checkpoint-control) serializes retained owners, restores an independent oscillator and checks 200 steps for each method. | This example checks deterministic continuation in one process. It does not implement periodic recovery from a worker crash. |
| Local sweeps | 34 of 44 studies use local sweeps in each profile. [Ising scaling](../cases/advanced/08-ising/campaigns/critical-behavior/studies/scaling/wf_configs/parameters.json) varies size, temperature and replica. The adapter derives task seeds with `shared_seed`. | One analysis sees all chains in the sweep. The local `replica` input does not repeat the analysis. |
| [Whole-graph replicates](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/7-parameter-sweeps-and-replicates.md) and [branched dependencies](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/8-phases-and-dependencies.md) | [Brownian crossover](../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/crossover/wf_configs/study.json) repeats four phases three times. Displacement and velocity analyses share one recording. The final phase checks both seeds. | Each replicate gets its own result. These studies do not sweep a global parameter across the whole graph. |
| Campaigns | The [fluid](cases/10-lennard-jones.md) has separate pressure and transport objectives. The other nine models each have one. | All data dependencies stay inside individual studies. No campaign member consumes another member’s output. |
| [Task reuse](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/11-reusing-results.md) | [Run a standalone study again](execution.md#reuse-completed-tasks) with `--reuse-from`. Workflow checks the source archive before accepting previous results. | The launcher accepts a study ID in the current store. Reuse operates at task boundaries. |
| Capture, persistence and reports | The [launcher](../runner/src/launch.rs) checks inputs, starts a headless engine, waits for completion and opens the archive. The [report builder](../runner/src/results.rs) links the processed figures and tables. | `./physics export RUN_ID` recovers completed products from filesystem storage. It does not advance the model. |

## Other capabilities without a worked example

The examples leave some specialized features open. The heat case uses a periodic field and the capacitor supplies a matrix-vector callback. Neither assembles a [sparse matrix](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/docs/COVERAGE.md). The Ising case uses a discrete energy observable. The Brownian case still computes kinetic statistics directly.

- **Compute and math.** The [low-level compute API](https://github.com/dingyisun0101/staged-compute/blob/d361b55213554dcfa61c9f927cf4163f3617355c/README.md) and [custom resident kernels](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/docs/RESIDENT-KERNELS.md) would suit an example for library authors. The current eigenvalue examples also leave out [reusable linear solves](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/docs/SHARED-FACTORIZATIONS.md), precision comparisons and simultaneous updates.
- **Physics.** The chain uses a linear spring network. It does not exercise [graph threshold dynamics](https://github.com/dingyisun0101/staged-physics/blob/f906a6a8632f7331b9152b1e61f3acd76a3d5253/src/model/network.rs), changing spring connections, box collisions or [categorical replacement](https://github.com/dingyisun0101/staged-physics/blob/f906a6a8632f7331b9152b1e61f3acd76a3d5253/src/interaction/replacement.rs).
- **Workflow.** The cases use the simulation adapter. There is no example of a custom [multi-member execution unit](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/5-scientific-models.md). Workflow’s [live controls](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/10-running-and-monitoring.md), [remote stores](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/reference/storage.md), [sealing](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/reference/sealing.md) and Python bridge also lack runnable examples. The [Python comparison tool](../tools/compare.py) reads exported files directly.

## Updating the suite

When an upstream change is needed, publish and verify its crate before developing against the new release. Older releases can remain available for other consumers. Repeat in dependency order for each affected package. Update exact versions in this workspace and regenerate the lockfile. Check both execution modes using the [verification procedure](verification.md). A clone needs no sibling repositories or Cargo source overrides.

Maintainers can run the [release check](../tools/check_releases.py) with Python 3.11 or later. It reads the workspace manifests, lockfile and crates.io index. Require exactly one locked crates.io version of each suite package. The online check verifies that each selected release is unyanked and its checksum matches. Check the legacy staged-cubecl-cpu backend only in lockfiles that still contain it. Use the offline option for historical checkouts.

```sh
python3 tools/check_releases.py
python3 tools/check_releases.py --offline
```
