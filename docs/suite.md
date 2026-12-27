# Learning the staged-science suite with Scientific Workflow

[Guide](README.md) · [Campaigns](workflow-and-campaigns.md) · [Execution](execution.md) · [Verification](verification.md)

Start with the [oscillator](cases/01-harmonic-oscillator.md) to follow a trajectory, or the [capacitor](cases/09-capacitor.md) to follow a solver that returns a result. In both examples the model owns the equations, a Workflow study defines the experiment and its analysis, and a campaign collects independent evidence for one question.

## Packages and responsibilities

The [workspace](../Cargo.toml) pins the application dependencies. The [lockfile](../Cargo.lock) selects one crates.io copy of each package. The model libraries build independently of Workflow.

| Package | What to look for |
| --- | --- |
| [scientific-workflow 0.23.0](https://crates.io/crates/scientific-workflow/0.23.0) | Project templates, schema 3 studies with scientific designs, admission, bounded progress, sweeps, seeds, execution reports and verified exports |
| [scientific-workflow-macros 0.3.0](https://crates.io/crates/scientific-workflow-macros/0.3.0) | Linked calculation and simulation registrations |
| [staged-compute 0.5.3](https://crates.io/crates/staged-compute/0.5.3) | Checked input records, named state, atomic proposals, shared component packing, deferred field and kernel construction, the shared Executor, placement, observations and checkpoint comparison |
| [staged-math 0.8.0](https://crates.io/crates/staged-math/0.8.0) | Named axes, vectors and matrices, samples, estimators, grids, CPU and CUDA stencils, spectral propagation, operator solves, distributions and periodic geometry |
| [staged-physics 0.6.0](https://crates.io/crates/staged-physics/0.6.0) | Spring and mass, motion, thermal ensembles, periodic cells, outward forces and force shifting |

Each experiment declares variable roles, estimators and units in `study.json`. See the [study design guide](workflow-and-campaigns.md). The ten cases own their physical assumptions, initial and boundary conditions,
update order, observables, estimators and scientific acceptance criteria. A
study selects the precision and workload. Workflow records the linked Compute
version and the execution evidence for that run.

For example, in the [chain](../cases/advanced/02-coupled-chain/algorithm.rs),
Physics supplies the force for a given extension. The case defines the two
bonds and chooses when to kick and drift. Math applies this local rule to a
grid with the boundary selected by the case. Compute keeps the named
components in the same order during storage and reconstruction.

## Basic usage

| Case and source | Technique | Independent check |
| --- | --- | --- |
| [01 · Oscillator](../cases/basic/01-harmonic-oscillator/src/algorithm.rs) | Declare position and velocity as one named state. Apply a linear spring and choose the Euler update order. | Exact orbit, quadratic invariant, restart and fitted period law |
| [07 · Kepler](../cases/basic/07-kepler/algorithm.rs) | Supply the inverse-square law to `Motion::kick` and `Motion::drift`. Fit the orbit with `Matrix::solve`. | Equal areas, orbital shape and period scaling |
| [03 · Heat](../cases/basic/03-heat-equation/algorithm.rs) | Use `stencil!` for forward Euler and reuse an inverse Fourier plan for the two other methods. The [stencil test](../cases/basic/03-heat-equation/simulation.rs) checks the alternating mode with `stencil::pointwise`. | Mode decay, stability boundary and pulse variance |
| [05 · Wells](../cases/basic/05-quantum-wells/algorithm.rs) | Diagonalize a real symmetric Hamiltonian. Reuse `DifferenceOperator` for real inverse iteration and complex midpoint steps. | Independent tridiagonal propagation and transfer period |
| [09 · Capacitor](../cases/basic/09-capacitor/algorithm.rs) | Restrict `LinearOperator` to the unknown voltages and solve by conjugate gradients. | Recomputed residual, uniform solution and charge versus energy |

## Advanced usage

| Case and source | Technique | Independent check |
| --- | --- | --- |
| [02 · Chain](../cases/advanced/02-coupled-chain/algorithm.rs) | Write velocity-first Euler in `advance`. Bind the pulse and packet columns using `stencil!` and periodic boundaries. | Stiffness spectrum, translation symmetry and packet speed |
| [04 · Wave packet](../cases/advanced/04-quantum-tunneling/algorithm.rs) | Compose three phase rotations with two transforms in `spectral::Propagation`. | Free propagation, normalization and independent diagonalization |
| [06 · Brownian motion](../cases/advanced/06-brownian-motion/algorithm.rs) | Apply `BathStep::propose` to equilibrium and cold-start ensembles. | Independent displacement and velocity estimates from each replicate |
| [08 · Ising](../cases/advanced/08-ising/algorithm.rs) | Address random draws by sweep, purpose and attempt. Validate integer energy with a separate staged bond reduction. | Exact enumeration, correlations, Binder crossings and exponent uncertainties |
| [10 · Fluid](../cases/advanced/10-lennard-jones/algorithm.rs) | Use `PeriodicCell` for the particle and Cartesian axes, apply `PairValue::force_shifted` and advance with Verlet. | Conservation, pressure and diffusion from two estimators |

## Choosing mathematical objects

Begin with the question a quantity answers. The size of a collection alone cannot tell you whether it represents coordinates, independent particles, observations over time or Fourier coefficients.

| If the quantity represents | Use | What the choice makes explicit |
| --- | --- | --- |
| One value per particle, mode or site | `Axis` and `Vector` | The identity of the space on which the values live |
| Position of every particle in each coordinate | `Matrix` | Particle rows and coordinate columns serve different roles |
| A sequence of observations or pairs | `Samples` or `Series` | Observations have an order and can accumulate as the experiment runs |
| A field sampled over an interval | `Grid` with `Nodes` | The boundary placement determines the spacing |
| A function and its Fourier coefficients | `Transform` | The direct and frequency axes differ even for equal sizes. Normalization is explicit |
| A discrete linear map | `Matrix`, `DifferenceOperator` or `LinearOperator` | Choose dense entries, a difference law or an action on a vector |
| An experimental comparison | `StudyDesign` | The question names the predictor, controls, replicates, numerical settings and estimators |

For example, the [Brownian calculation](../cases/advanced/06-brownian-motion/algorithm.rs) prepares a normal distribution on the particle axis. Its observation is the average of products of velocities for the **same particle** at two times.

```rust
let particles = Axis::named("particle", n)?;
let draw = random.draws(Purpose::fixed("thermal equilibrium", 1), 0);
let initial = Normal::new(0., s.temperature.sqrt())?.sample(&particles, draw);
```

Inside the observation, `initial.dot(&self.thermal)?` forms the sum. Reuse the particle axis for both vectors. Creating a second axis with the same name and length identifies another space, so the checked dot product rejects it. Splitting the bath draws by that axis keeps the two ensembles on disjoint draws. The model chooses the physical update. Compute publishes the new position and both velocities together after a successful proposal.

For complex amplitudes, `dot` is bilinear and `inner` conjugates the left argument. The [tunneling experiment](../cases/advanced/04-quantum-tunneling/algorithm.rs) normalizes with grid weight $a$. The [well experiment](../cases/basic/05-quantum-wells/algorithm.rs) stores amplitudes already weighted by $\sqrt{a}$ and checks probability with unit weight. A representation choice alone cannot establish the integration measure.

Scalar arithmetic in the prepared model uses the selected real width. Counts and indices still drive loops. Named axes check compatibility in operations that combine spaces. The application remains responsible for unit conversions, the physical model, sampling windows and sufficient numerical resolution. Provider adapters handle storage and device transfer.

## Deferred type manifestation

Follow the [oscillator step](../cases/basic/01-harmonic-oscillator/src/algorithm.rs) from the equations to a simulation.

1. The [input declaration](../cases/basic/01-harmonic-oscillator/src/model.rs) uses [`compute::parameters!`](https://github.com/dingyisun0101/staged-compute/blob/v0.5.3/src/parameters.rs). Mass, stiffness, amplitude and time step are `Real`. The choice of integrator and geometry stays explicit.
2. The [simulation](../cases/basic/01-harmonic-oscillator/src/simulation.rs) declares `Dynamics` and `Phase` together with `model!`. The step reads the old phase by name and returns the next one. The two coordinates always advance together.
3. Workflow supplies one precision from the [study](../cases/basic/03-heat-equation/campaigns/thermal-diffusion/studies/alternating/wf_configs/study.json) through the admitted executor. `real_module!` compiles the same source for both widths. `specialize!` selects the implementation. At this point `input.resolve(fields)?` converts the real inputs together. A conversion that overflows or rounds a nonzero input to zero reports the input name.
4. The simulation attaches the initial phase, step and observer. The [named state API](https://github.com/dingyisun0101/staged-compute/blob/v0.5.3/src/named.rs) handles field layout, initial packing, atomic updates and checkpoint registration.

```rust
dynamics.initialize(initial)
    .evolve("Euler step", advance)
    .manifest(fields, observe)?
```

Use `state!` alone for named coordinates such as the [Kepler orbit](../cases/basic/07-kepler/algorithm.rs). For one-dimensional nearest-neighbor dynamics, use [`stencil!`](#reuse-the-same-model-in-a-test-and-in-workflow). The simulation packs the named components into contiguous planes. The [heat simulation](../cases/basic/03-heat-equation/simulation.rs) prepares a Fourier plan only for midpoint and exact propagation. Its [forward Euler rule](../cases/basic/03-heat-equation/algorithm.rs) reads three neighboring temperatures. The [Ising sampler](../cases/advanced/08-ising/algorithm.rs) preserves exact spin labels and bond totals. Indices, sweep counters and random seeds also keep their integer representations.

For a simulation with ordinary study observations, Workflow's [oscillator example](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/examples/oscillator/src/main.rs) uses `Context::start_named` and binds the projections `|s| s.position` and `|s| s.energy`. This repository's [checkpoint experiment](../runner/src/oscillator.rs) uses the prepared plan directly to start both the original and restored runs.

Model parameters on disk and exported measurements use a common double-precision interchange format. An export widens completed single-precision values. It cannot recover lost digits. The runner performs cross-trajectory fits in double precision and records the simulation width separately.

## From an equation to a report

1. The [launcher](../runner/src/launch.rs) renders the run configuration, checks the linked graph and waits for its terminal outcome. The input folders remain unchanged.
2. The [adapter](../runner/src/backend.rs) uses Workflow's staged context. All plans share the admitted resources of their task. The [Executor interface](https://github.com/dingyisun0101/staged-compute/blob/v0.5.3/src/execution.rs) also accepts a standalone context for numerical tests.
3. The [oscillator](../runner/src/oscillator.rs) records two observations on separate schedules. The [other cases](../runner/src/studies.rs) return typed calculation results. Advanced cases yield at completed blocks so Workflow can check cancellation.
4. The [site stencil](https://github.com/dingyisun0101/staged-math/blob/v0.8.0/src/stencil/batch.rs) and [spectral program](https://github.com/dingyisun0101/staged-math/blob/v0.8.0/src/spectral.rs) register resident CUDA providers. The chain and forward Euler heat solver use the site stencil. The tunneling model uses the spectral provider. The remaining methods run on the host. See [what the counters measure](execution.md#check-for-numerical-gpu-work).
5. The [Brownian graph](../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/crossover/wf_configs/study.json) repeats all four phases three times. Two estimators share each verified calculation result. The final analysis checks that the seeds agree.
6. Each analysis publishes tables, fits and plots. The [report builder](../runner/src/results.rs) links them and extracts the estimates without refitting. [Task reuse](execution.md#reuse-completed-tasks) can recover compatible completed work.

### Reuse the same model in a test and in Workflow

A model accepts `&dyn Executor`. The [reference tests](../cases/tests/reference.rs) pass a standalone `ExecutionContext`. The [runner](../runner/src/studies.rs) passes the admitted Workflow context and supplies `task::progress` to the advanced solves. This keeps scientific equations, initial conditions and the choice of safe suspension points in the model. Workflow counts completed blocks and owns cancellation, admission and publication.

The [pulse study](../cases/advanced/02-coupled-chain/algorithm.rs) declares a single-site equation. All three records come from one instant. The center velocity changes first and the position uses its new value.

```rust
staged_math::stencil! {
    parameters Dynamics { stiffness: Real, mass: Real, dt: Real }
    state Phase { position: Real, velocity: Real }

    /// Symplectic Euler kicks the velocity before drifting the position.
    fn advance(site: Site, p: &Dynamics) -> Phase {
        let extension = 2. * site.center.position - (site.left.position + site.right.position);
        let acceleration = staged_physics::spring_force(p.stiffness, extension) / p.mass;
        let velocity = site.center.velocity + p.dt * acceleration;
        let position = site.center.position + p.dt * velocity;
        Phase { position, velocity }
    }
}
```

Here `Evolution` names `staged_math::stencil::Fields`. The [chain simulation](../cases/advanced/02-coupled-chain/simulation.rs) supplies the grid, edges, initial planes and executor. Both matrices use the same site and excitation axes. The manifest selects the width for the complete state.

```rust
let initial = Phase { position, velocity };
let mut run = Evolution::start(
    fields, ctx, dynamics, initial.into_components(), Boundary::Periodic,
)?;
run.advance(1)?;
let displacement = run.sample(Phase::from_components)?.position;
```

The host evaluates the equation directly. For CUDA, staged-math records the arithmetic once, then compiles a kernel for that precision and boundary. This interface supports pure nearest-neighbor arithmetic with `+`, `-`, `*`, `/` and negation. See the [transport example](https://github.com/dingyisun0101/staged-math/blob/v0.8.0/examples/transport.rs) for a one-component rule with clamped or periodic edges. The [spring law](https://github.com/dingyisun0101/staged-physics/blob/v0.6.0/src/spring.rs) accepts both native scalars and symbolic stencil components. The case owns the Euler order.

To inspect the policy before execution, run `./physics check coupled-chain --study pulse --require-gpu`. The member must show one calculation, one program and `{"require":"gpu"}`. After running, compare `usage.plans[0].runs[0].confirmed_steps` and `usage.gpu_steps` with the requested step count. The `pulse` study uses 768 steps for the quick profile and 3,072 for the full profile.

The [project API](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/rust/src/project/api.md) supplies the runtime configuration and applies the chosen profile to the same scientific graph. The [archive API](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/rust/src/artifact/api.md) resolves current task receipts, checks their digests and selects the processed products. The application adds the question, estimates and links in `index.html`.

## Coverage limits

The ten cases use both widths. The specialized open-chain RK4, BAOAB and
particle field programs in staged-physics still require binary64. They reject
a single-precision manifest. The examples use the width-generic laws and
compose their own updates.

The cases use one study-selected precision per simulation, local filesystem archives and a headless Rust runner. They leave adaptive precision selection, automatic cost calibration, live dashboards, remote stores, sealing, Python stages and coordinated multi-member workloads to the upstream examples. The periodic chain and sequential spin sampler have different boundary and update rules from the suite's open chain and synchronous graph examples.

## Updating the suite

Publish and verify any necessary upstream change in dependency order first. After verifying each replacement, yank its superseded release and confirm the registry status of both versions before updating dependents. Refresh the exact pins and lockfile together. The [release checker](../tools/check_releases.py) requires Python 3.11 or later and rejects the retired CubeCL backend. Online verification checks the selected versions, yanked flags and registry checksums. Use `--latest` during an upgrade to also compare with the newest unyanked stable releases. Offline verification only checks local sources and pins.

```sh
python3 tools/check_releases.py
cargo tree --locked --all-features -i staged-compute
cargo test --workspace --locked
cargo test --workspace --locked --features cuda
```
