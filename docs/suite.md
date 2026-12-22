# What the staged-science suite supplies

[Project guide](README.md) · [Campaigns](workflow-and-campaigns.md) · [Execution](execution.md)

The following assessment uses the source revisions linked below. It distinguishes a built-in numerical operation from a method assembled by a project. Neither implies that a chapter has already been implemented or benchmarked.

| Layer | Responsibility | Source reviewed |
| --- | --- | --- |
| staged-compute | Resource admission, reusable execution, device selection and reporting | [90f6bb9](https://github.com/dingyisun0101/staged-compute/blob/90f6bb99d2b7d3a433ca5fc582f73a9fc490deba/docs/WORKFLOW.md) |
| staged-math | Numerical domains, arrays, operations, random streams, solvers and transforms | [bee204c](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/docs/COVERAGE.md) |
| staged-physics | Physical state, laws, interactions, evolution and observations | [9070368](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/docs/CONTRACT.md) |
| Scientific Workflow | Study and campaign lifecycle, parameter expansion, recording and artifact access | [d2a09d4](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/docs/target-architecture.md) |

The [physics development snapshot](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/README.md) is unpublished. Its [manifest](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/Cargo.toml) pins staged-math, whose [manifest](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/Cargo.toml) pins staged-compute. Use one compatible mathematical source across the workspace when enabling extra features. The planned runner uses the Workflow development simulation API. Lock and verify the full dependency graph when implementing the first case.

## Case-by-case assessment

The first eight projects can be expressed using the reviewed interfaces. **Built in** means the suite provides the central numerical operation. **Compose** means the case defines an update with public operations or a checked CPU kernel. **Extend** marks a reusable capability needed for the intended advanced lesson.

| Case | Reuse today | Work left to the project or suite |
| --- | --- | --- |
| [01 · Spring](cases/01-harmonic-oscillator.md)<br>**Built in** | [Particle dynamics](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/src/model/particles.rs) with [two Euler variants](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/src/evolution/euler.rs) | Specify a fixed anchor, measure periods and test phase and energy. |
| [02 · Chain](cases/02-coupled-chain.md)<br>**Built in** | [LinearSpringNetwork](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/src/model/linear_springs.rs) and mathematical eigensolvers | Construct ring weights and extract frequencies. Dense storage is suitable for small systems. |
| [03 · Heat](cases/03-heat-equation.md)<br>**Compose** | Matrix actions, [shared factorization](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/docs/SHARED-FACTORIZATIONS.md) and Fourier transforms | Assemble explicit and implicit schemes. A cyclic tridiagonal solver would reduce the cost of large periodic systems. |
| [04 · Barrier](cases/04-quantum-tunneling.md)<br>**Compose** | [Complex FFTs](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/tests/consumer/tests/complex_fourier.rs) and elementwise operations | Compose the two potential half steps and kinetic propagation. Specify spectral conventions and scattering measurements. |
| [05 · Wells](cases/05-quantum-wells.md)<br>**Built in** | [Hermitian eigendecomposition](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/tests/consumer/tests/linear_algebra.rs) and complex linear solves | Build the Hamiltonian and independent propagator. Sparse partial eigensolvers would help on larger grids. |
| [06 · Brownian motion](cases/06-brownian-motion.md)<br>**Compose displacement** | [Exact velocity thermostat](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/src/evolution/langevin.rs) and [indexed randomness](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/src/algorithm/random/identity.rs) | Specify displacement integration and test its bias. Exact velocity sampling alone does not give exact displacements. |
| [07 · Kepler](cases/07-kepler.md)<br>**Compose** | [Signed radial power law](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/src/law/radial.rs) and ordered updates | Supply direction and compose velocity Verlet. Reusable particle kick and drift operations would also serve 10. |
| [08 · Ising](cases/08-ising.md)<br>**Compose spin update** | [Integral Ising energy](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/tests/read_only_observations.rs), lattice topology and indexed draws | Supply a sequential spin-flip rule through the [CPU kernel interface](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/docs/RESIDENT-KERNELS.md). A reusable Metropolis transition is a candidate for staged-physics. Address field units explicitly. |
| [09 · Capacitor](cases/09-capacitor.md)<br>**Extend math** | Sparse matrix actions and dense reference solves | Add a reusable sparse or matrix-free conjugate-gradient solver to staged-math for the intended large-grid study. |
| [10 · Fluid](cases/10-lennard-jones.md)<br>**Extend math and physics** | Particle state, box wrapping and kinetic observables | Add periodic candidate search to staged-math and consistent pair forces, energies and particle integration to staged-physics. |

## Expansion priorities

1. **Particle integration and sparse solves.** Share kick and drift effects across spring, orbit and fluid models once the use cases establish a common contract. For conjugate gradients expose convergence criteria, residual history and a clear nonconvergence outcome. The existing [factorization workspace](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/docs/WORKING-STORAGE.md) can be dense even for sparse input.
2. **Interactions and sampling.** Provide minimum-image displacements with periodic candidate lists, pair energy consistent with the selected force cutoff, and an ordered Metropolis operation if the Ising case needs a high-level interface. The [current spatial index](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/src/structure/spatial/definition.rs) is nonperiodic. Wrapping coordinates alone can miss neighbors.
3. **Structured linear algebra.** Consider ordinary and cyclic tridiagonal solvers and sparse low-eigenpair methods when the dense reference cases become too large.

A tiny dense capacitor or an all-pairs fluid remains useful as an independent check. The larger projects specifically teach sparse iteration and periodic neighbor search. Reusable numerical extensions belong upstream. Geometry, physical assumptions, controls, estimates and interpretation stay with each case. The proposed GPU toggle uses existing backend contracts.
