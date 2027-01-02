# Wishbone and Scientific Workflow

[Guide](README.md) · [Campaigns](workflow-and-campaigns.md) · [Execution](execution.md) · [Verification](verification.md)

## Packages and responsibilities

The [workspace](../Cargo.toml) selects Scientific Workflow with its `wishbone` adapter. Workflow resolves campaign settings, supplies seeds and task grants, and stores the recorded results. The [runner](../runner/src/studies.rs) binds models to that adapter. The oscillator uses a [simulation](../runner/src/oscillator.rs) because its successive observations and restart evidence are part of the experiment. Each other model returns one typed calculation result per selected trajectory.

The [numerical library](../cases/src/lib.rs) and [oscillator](../cases/basic/01-harmonic-oscillator/src/lib.rs) build independently of Workflow. They use the Wishbone runtime admitted by their caller. A [shared library](../numerics/src/lib.rs) checks the requested numerical width, converts numerical objects at reporting boundaries and supplies [statistical estimates](../numerics/src/statistics.rs). Wishbone Physics supplies exact bath coefficients.

### Using the current Wishbone API

The migration targets the [Wishbone catalog](https://github.com/dingyisun0101/Wishbone/blob/38f2a94/docs/catalog/README.md) and [Physics catalog](https://github.com/dingyisun0101/Wishbone/blob/38f2a94/physics/docs/catalog.md) at `38f2a94`. Package versions are unchanged from the first migration. The [verification notes](verification.md#current-api-checks-at-38f2a94) distinguish current API checks from historical campaign measurements.

- Workflow holds the runtime owner and supplies each task’s execution scope. The [runner](../runner/src/backend.rs) starts a task observation with `init.wishbone_activity()?` and checks the resulting `WishboneReport` against each model’s operation counts. The [standalone test](../numerics/tests/standalone.rs) checks that choosing model precision preserves an existing worker limit and memory budget.
- The [Brownian calculation](../cases/advanced/06-brownian-motion/algorithm.rs) imports the velocity bath, friction rate and thermal energy from `wishbone_physics::thermal`. Mass and time step retain their common physical types.
- The [coupled chain](../cases/advanced/02-coupled-chain/algorithm.rs) uses an [ordered linear combination](https://github.com/dingyisun0101/Wishbone/blob/38f2a94/docs/catalog/calculate-tensor.md#linear_combination) for the position drift. Its [family Fourier transform](https://github.com/dingyisun0101/Wishbone/blob/38f2a94/docs/catalog/calculate-family.md#fourier_transform) groups independent signals by mode. The original complex forward convention and frequency bins stay the same.
- The wave packet and spectral heat methods borrow a Fourier plan immutably. The [heat solver](../cases/basic/03-heat-equation/algorithm.rs) keeps the initial spectrum as a Wishbone vector and chains the spectral multiplication into the inverse transform. CPU and mixed execution follow the same expression.
- The [fluid solver](../cases/advanced/10-lennard-jones/algorithm.rs) requests all unordered pairs inside the cutoff with `PairSelection::All`. Wishbone chooses the traversal strategy and preserves endpoint order.
- The prelude brings calculation traits into scope anonymously. Selective imports name `wishbone::types::ResultIn` for calculation destinations and `wishbone::storage::IntoStorage` for consuming a tensor at an observation boundary.

## Choosing mathematical objects

| Model | Main calculation | Independent check |
| --- | --- | --- |
| [01 · Oscillator](../cases/basic/01-harmonic-oscillator/src/algorithm.rs) | Typed scalar kick and drift | Exact orbit, quadratic invariant and restart |
| [02 · Coupled chain](../cases/advanced/02-coupled-chain/algorithm.rs) | Two-dimensional periodic stencil with one column per initial condition | Symmetric spectrum, dispersion, crossing period and translation symmetry |
| [03 · Heat](../cases/basic/03-heat-equation/algorithm.rs) | Forward stencil or discrete Fourier multipliers | Exact alternating mode and pulse variance |
| [04 · Wave packet](../cases/advanced/04-quantum-tunneling/algorithm.rs) | Symmetric split step with complex transforms | Small-grid eigensystem and free propagation |
| [05 · Wells](../cases/basic/05-quantum-wells/algorithm.rs) | Symmetric eigensystem and tridiagonal factors | Box spectrum and transfer period from midpoint propagation |
| [06 · Brownian motion](../cases/advanced/06-brownian-motion/algorithm.rs) | Indexed normal draws and a Wishbone Physics bath | Equipartition and diffusion from displacements and velocities |
| [07 · Kepler](../cases/basic/07-kepler/algorithm.rs) | Fixed-step orbit and linear solve for five conic coefficients | Equal areas, reversal and period scaling |
| [08 · Ising](../cases/advanced/08-ising/algorithm.rs) | Sequential integer flips, indexed draws and periodic sign products | Exhaustive small-lattice energy levels and local flip identities |
| [09 · Capacitor](../cases/basic/09-capacitor/algorithm.rs) | Matrix-free conjugate gradient over free nodes | True residual, uniform field and charge versus energy |
| [10 · Fluid](../cases/advanced/10-lennard-jones/algorithm.rs) | Periodic neighbor search, pair forces and velocity Verlet | Shifted force derivative, virial and conservation |

Keep ordered observations in native vectors until a numerical operation needs a Wishbone axis. For the Ising model, each newly accepted spin affects the next proposal. The model therefore makes sequential updates, then passes the complete lattice to Wishbone for directional correlations. For the chain, independent columns advance together through a single stencil.

## Deferred type manifestation

The study chooses `f32` or `f64`. A Rust settings struct declares which fields are real quantities, counts or categorical choices. The model validates authored values and converts real fields once per solve. An overflowing input or a nonzero value that rounds to zero fails with the field name. Each trajectory uses its selected width through the numerical work. Exported coordinates and cross-trajectory fits use `f64`.

For example, consider a measured step `h` and a signed velocity `v`. These equivalent native Rust and Wishbone expressions both compute a displacement at binary64 precision.

```rust
let h = 0.125_f64;
let v = -0.25_f64;
let dx = h * v;
```

```rust
use wishbone::prelude::*;
let h = scalar!(Real, F64, 0.125);
let v = scalar!(Real, F64, -0.25);
let dx = (&h).result_in(NEW_OBJ).scalar_multiplication(&v)?.finish();
```

Neither scalar constructor starts the runtime. Matrix allocation, sampling and explicit placement run in the task scope. Standalone callers choose a width with `Execution::standalone` from either model library. The helper starts the default Wishbone runtime when needed and preserves a caller’s existing policy. Linked Workflow tasks use the grant from [the runner](../runner/src/backend.rs).

## From an equation to a report

1. Choose a study and its `parameters.json` or `quick.json`. The [heat study](../cases/basic/03-heat-equation/campaigns/thermal-diffusion/studies/relaxation/wf_configs/parameters.json) sweeps externally tagged excitation values. For instance, `{"mode":2}` selects a cosine and `{"profile":"pulse"}` selects a localized pulse.
2. Read the matching [settings](../cases/basic/03-heat-equation/model.rs), [precision selection](../cases/basic/03-heat-equation/simulation.rs) and [method](../cases/basic/03-heat-equation/algorithm.rs). Each method retains independent scientific checks.
3. Trace the output through [model-specific analysis](../cases/basic/03-heat-equation/analysis.rs) to the [study summary](../runner/src/studies.rs). Stored controls, seeds and execution evidence travel with the measurements.

### Integer input boundary

The [oscillator registration](../runner/src/oscillator.rs) flattens the independent model’s parameters alongside an optional `u64` checkpoint. The local Workflow adapter retains original number tokens through rendering and sweep selection. A count such as `256.0` can be decoded as an exact integer. A fractional count fails validation. The regression uses `9007199254740993.0` to catch rounding through a binary64 intermediate.

The numerical crates declare settings once with Serde and stay independent of Workflow. Only the [runner](../runner/src/studies.rs) registers each model with the Wishbone adapter. An independent oscillator caller starts the model, advances it and samples or restores its own checkpoint without creating a task plan. The seven [oscillator tests](../cases/basic/01-harmonic-oscillator/tests/oscillator.rs) now use the public model directly. Removing their private execution and schema wrapper reduced that file from 225 to 181 lines. Both registration macros infer the compute requirement from the selected adapter.

## Updating the suite

This migration uses local checkouts at the paths in [Cargo.toml](../Cargo.toml). Select Workflow revision `2b1f47a` on `codex/registry-release` and Wishbone revision `38f2a94` before building. The lockfile records the package versions only for these path dependencies. Check local dependency identity and run the complete test suite from the repository root.

```sh
python3 tools/check_releases.py --migration
cargo test --workspace --locked
cargo test --workspace --locked --all-features
python3 -m unittest discover -s tools
```

For a release, remove the local upstream paths, select exact published versions and regenerate [Cargo.lock](../Cargo.lock). Run `python3 tools/check_releases.py` online. It requires a single unyanked registry release with a matching checksum for Workflow, its macros, Wishbone, Wishbone Physics and Wishbone CUDA. Repeat the locked tests and [device checks](verification.md). Keep existing releases available.
