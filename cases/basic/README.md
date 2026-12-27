# Basic usage

[Project guide](../../docs/README.md#basic-usage) · [Sample results](../../results/README.md#basic-usage)

Run these commands from the repository root. Append `--quick` for the compact profile.

| Case | Source | What to trace | Run | Measurements |
| --- | --- | --- | --- | --- |
| [01 · harmonic-oscillator](../../docs/cases/01-harmonic-oscillator.md) | [Algorithm](01-harmonic-oscillator/src/algorithm.rs) · [Simulation](01-harmonic-oscillator/src/simulation.rs) · [Analysis](01-harmonic-oscillator/src/analysis.rs) | `advance` chooses the drift velocity | `./physics run harmonic-oscillator` | [Analysis and plots](../../results/basic/01-harmonic-oscillator/README.md) |
| [07 · kepler](../../docs/cases/07-kepler.md) | [Algorithm](07-kepler/algorithm.rs) · [Simulation](07-kepler/simulation.rs) · [Analysis](07-kepler/analysis.rs) | `advance` splits the kick around the drift | `./physics run kepler` | [Analysis and plots](../../results/basic/07-kepler/README.md) |
| [03 · heat-equation](../../docs/cases/03-heat-equation.md) | [Algorithm](03-heat-equation/algorithm.rs) · [Simulation](03-heat-equation/simulation.rs) · [Analysis](03-heat-equation/analysis.rs) | `advance` diffuses heat between three adjacent cells | `./physics run heat-equation` | [Analysis and plots](../../results/basic/03-heat-equation/README.md) |
| [05 · quantum-wells](../../docs/cases/05-quantum-wells.md) | [Algorithm](05-quantum-wells/algorithm.rs) · [Simulation](05-quantum-wells/simulation.rs) · [Analysis](05-quantum-wells/analysis.rs) | `Midpoint::advance` reuses the tridiagonal factors | `./physics run quantum-wells` | [Analysis and plots](../../results/basic/05-quantum-wells/README.md) |
| [09 · capacitor](../../docs/cases/09-capacitor.md) | [Algorithm](09-capacitor/algorithm.rs) · [Simulation](09-capacitor/simulation.rs) · [Analysis](09-capacitor/analysis.rs) | `laplacian` applies a five-point stencil to free nodes | `./physics run capacitor` | [Analysis and plots](../../results/basic/09-capacitor/README.md) |
