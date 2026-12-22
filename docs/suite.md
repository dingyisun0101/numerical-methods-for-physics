# What the staged-science suite supplies

[Project guide](README.md) · [Campaigns](workflow-and-campaigns.md) · [Execution](execution.md) · [Verification](verification.md)

The [workspace manifest](../Cargo.toml) pins the three direct scientific dependencies. [Cargo.lock](../Cargo.lock) records registry sources and checksums for the full dependency tree. Only the project's own model and runner crates use workspace paths.

| Published package | Role in a run |
| --- | --- |
| [scientific-workflow 0.19.0](https://crates.io/crates/scientific-workflow/0.19.0) | Expand studies, control resources, capture inputs, record results and verify artifacts |
| [scientific-workflow-macros 0.2.3](https://crates.io/crates/scientific-workflow-macros/0.2.3) | Register model types with the linked Workflow runner |
| [staged-compute 0.2.0](https://crates.io/crates/staged-compute/0.2.0) | Admit resources and report device use and transfers |
| [staged-cubecl-cpu 0.1.1](https://crates.io/crates/staged-cubecl-cpu/0.1.1) | CPU support for the compute layer |
| [staged-math 0.3.0](https://crates.io/crates/staged-math/0.3.0) | Arrays, transforms, eigensystems, indexed randomness, matrix-free iteration and periodic pairs |
| [staged-physics 0.1.0](https://crates.io/crates/staged-physics/0.1.0) | Particle evolution, spring networks, thermostats and shifted-force interactions |

## Which methods needed upstream work?

| Project | Suite contribution | Project contribution |
| --- | --- | --- |
| [01 · Spring](cases/01-harmonic-oscillator.md) | Particle state and Euler updates | Anchor, crossing interpolation, phase and period fits |
| [02 · Chain](cases/02-coupled-chain.md) | Linear spring network, Hermitian spectrum and Fourier transforms | Ring weights, mean-free perturbation and dispersion estimates |
| [03 · Heat](cases/03-heat-equation.md) | Complex transforms | Real-space stencil and diagonal Fourier multipliers for midpoint and exact discrete propagation |
| [04 · Barrier](cases/04-quantum-tunneling.md) | Retained tensor updates, FFTs and complex products | Potential and kinetic phases, scattering regions and incident spectrum |
| [05 · Wells](cases/05-quantum-wells.md) | Hermitian eigensolver | Box Hamiltonian and independent tridiagonal midpoint propagation |
| [06 · Brownian motion](cases/06-brownian-motion.md) | Indexed draws and exact Langevin velocity update | Trapezoidal displacement, thermalization and two diffusion estimates |
| [07 · Kepler](cases/07-kepler.md) | New [kick and drift](https://github.com/dingyisun0101/staged-physics/blob/f906a6a8632f7331b9152b1e61f3acd76a3d5253/src/evolution/splitting.rs) shared with the fluid | Newtonian acceleration, ellipse fit, area rates and timing |
| [08 · Ising](cases/08-ising.md) | Indexed random streams | Sequential Metropolis proposals, exact enumeration, correlations and finite-size fits |
| [09 · Capacitor](cases/09-capacitor.md) | New [matrix-free conjugate gradients](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/src/algorithm/iterative.rs) with residual history and a recomputed residual | Dirichlet elimination, stencil, charge and discrete energy |
| [10 · Fluid](cases/10-lennard-jones.md) | New [periodic cell list](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/src/structure/periodic.rs), [shifted pair law and accumulation](https://github.com/dingyisun0101/staged-physics/blob/f906a6a8632f7331b9152b1e61f3acd76a3d5253/docs/PAIRS.md) and kick/drift | Equilibration, Verlet ordering, structure, virial pressure and transport |

The [oscillator adapter](../runner/src/oscillator.rs) and [other model registrations](../runner/src/studies.rs) use the same [resource adapter](../runner/src/backend.rs). The model code has no Workflow dependency. The GPU option uses existing compute policies. The new conjugate-gradient and pair routines execute on the host.

## Updating the suite

When an upstream change is needed, publish and verify its crate first, then yank superseded versions before developing against the new release. Repeat in dependency order for each affected package. Update exact versions in this workspace and regenerate the lockfile. Check both execution modes using the [verification procedure](verification.md). A clone needs no sibling repositories or Cargo source overrides.

Maintainers can run the [release check](../tools/check_releases.py) with Python 3.11 or later. It reads the workspace manifests, lockfile and crates.io index. The online check requires a single active version of each suite package with a matching checksum. Use the offline option to check a historical checkout after the active versions change.

```sh
python3 tools/check_releases.py
python3 tools/check_releases.py --offline
```
