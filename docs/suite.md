# Learning the staged-science suite with Scientific Workflow

[Guide](README.md) · [Campaigns](workflow-and-campaigns.md) · [Execution](execution.md) · [Verification](verification.md)

Start with the [oscillator](cases/01-harmonic-oscillator.md) to follow a trajectory, or the [capacitor](cases/09-capacitor.md) to follow a solver that returns a result. In both examples the model owns the equations, a Workflow study defines the experiment and its analysis, and a campaign collects independent evidence for one question.

## Packages and responsibilities

The [workspace](../Cargo.toml) pins the application dependencies. The [lockfile](../Cargo.lock) selects one crates.io copy of each package. The model libraries build independently of Workflow.

| Package | What to look for |
| --- | --- |
| [scientific-workflow 0.20.1](https://crates.io/crates/scientific-workflow/0.20.1) | Schema 3 studies, task admission, sweeps, seeds, capture and verified results |
| [scientific-workflow-macros 0.3.0](https://crates.io/crates/scientific-workflow-macros/0.3.0) | Linked calculation and simulation registrations |
| [staged-compute 0.3.1](https://crates.io/crates/staged-compute/0.3.1) | Typed fields, ordered transitions, reusable plans, observations and portable checkpoints |
| [staged-math 0.4.2](https://crates.io/crates/staged-math/0.4.2) | Fourier plans, symmetric eigenpairs, indexed draws, periodic geometry and matrix-free conjugate gradients |
| [staged-physics 0.2.2](https://crates.io/crates/staged-physics/0.2.2) | Linear springs, the isolated Langevin bath and signed kick and drift maps |

## Basic usage

| Case and source | Technique | Independent check |
| --- | --- | --- |
| [01 · Oscillator](../cases/basic/01-harmonic-oscillator/src/state.rs) | Declare position and velocity as one field. Apply a linear spring and choose the Euler update order. | Exact orbit, quadratic invariant, restart and fitted period law |
| [07 · Kepler](../cases/basic/07-kepler/model.rs) | Supply the inverse-square acceleration between kick and drift maps. | Equal areas, orbital shape and period scaling |
| [03 · Heat](../cases/basic/03-heat-equation/model.rs) | Reuse an inverse Fourier plan. Use a separate field transition for the alternating mode. | Mode decay, stability boundary and pulse variance |
| [05 · Wells](../cases/basic/05-quantum-wells/model.rs) | Diagonalize a real symmetric Hamiltonian. | Independent tridiagonal propagation and transfer period |
| [09 · Capacitor](../cases/basic/09-capacitor/model.rs) | Supply a five-point operator to conjugate gradients. | Recomputed residual, uniform solution and charge versus energy |

## Advanced usage

| Case and source | Technique | Independent check |
| --- | --- | --- |
| [02 · Chain](../cases/advanced/02-coupled-chain/model.rs) | Batch translated pulses and a complex packet on a periodic lattice with a velocity-first Euler transition. | Stiffness spectrum, translation symmetry and packet speed |
| [04 · Wave packet](../cases/advanced/04-quantum-tunneling/model.rs) | Compose three phase rotations with two Fourier transitions. | Free propagation, normalization and independent diagonalization |
| [06 · Brownian motion](../cases/advanced/06-brownian-motion/model.rs) | Apply an exact velocity bath to equilibrium and cold-start ensembles. | Independent displacement and velocity estimates from each replicate |
| [08 · Ising](../cases/advanced/08-ising/model.rs) | Address random draws by sweep, purpose and attempt. Validate integer energy with a separate staged bond reduction. | Exact enumeration, correlations, Binder crossings and exponent uncertainties |
| [10 · Fluid](../cases/advanced/10-lennard-jones/model.rs) | Reuse an indexed periodic neighbor workspace, accumulate force-shifted pairs and advance with Verlet. | Conservation, pressure and diffusion from two estimators |

## From an equation to a report

1. The [launcher](../runner/src/launch.rs) renders the run configuration, checks the linked graph and waits for its terminal outcome. The input folders remain unchanged.
2. The [adapter](../runner/src/backend.rs) uses Workflow's staged context. All plans share the admitted resources of their task. The [model interface](../cases/src/execution.rs) also accepts a standalone context for numerical tests.
3. The [oscillator](../runner/src/oscillator.rs) records two observations on separate schedules. The [other cases](../runner/src/studies.rs) return typed calculation results. Advanced cases yield at completed blocks so Workflow can check cancellation.
4. The [CUDA implementations](../cases/src/cuda.rs) register a complete resident block for each of two model-specific programs. The other cases run on the host. See [what the counters measure](execution.md#check-for-numerical-gpu-work).
5. The [Brownian graph](../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/crossover/wf_configs/study.json) repeats all four phases three times. Two estimators share each verified calculation result. The final analysis checks that the seeds agree.
6. Each analysis publishes tables, fits and plots. The [report builder](../runner/src/results.rs) links them and extracts the estimates without refitting. [Task reuse](execution.md#reuse-completed-tasks) can recover compatible completed work.

## Coverage limits

The cases use double precision, local filesystem archives and a headless Rust runner. They leave adaptive precision selection, automatic cost calibration, live dashboards, remote stores, sealing, Python stages and coordinated multi-member workloads to the upstream examples. The periodic chain and sequential spin sampler have different boundary and update rules from the suite's open chain and synchronous graph examples.

## Updating the suite

Publish and verify any necessary upstream change in dependency order first. Keep older releases available for other consumers. Refresh the exact pins and lockfile together. The [release checker](../tools/check_releases.py) requires Python 3.11 or later and rejects the retired CubeCL backend. Online verification checks the selected versions, yanked flags and registry checksums. Use `--latest` during an upgrade to also compare with the newest unyanked stable releases. Offline verification only checks local sources and pins.

```sh
python3 tools/check_releases.py
cargo tree --locked --all-features -i staged-compute
cargo test --workspace --locked
cargo test --workspace --locked --features cuda
```
