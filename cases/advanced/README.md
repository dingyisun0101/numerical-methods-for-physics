# Advanced usage

[Project guide](../../docs/README.md#advanced-usage) · [Sample results](../../results/README.md#advanced-usage)

Run these commands from the repository root. Append `--quick` for the compact profile.

| Case | Source | What to trace | Run | Measurements |
| --- | --- | --- | --- | --- |
| [02 · coupled-chain](../../docs/cases/02-coupled-chain.md) | [Algorithm](02-coupled-chain/algorithm.rs) · [Simulation](02-coupled-chain/simulation.rs) · [Analysis](02-coupled-chain/analysis.rs) | `advance` kicks one mass and then drifts it using its new velocity | `./physics run coupled-chain` | [Analysis and plots](../../results/advanced/02-coupled-chain/README.md) |
| [04 · quantum-tunneling](../../docs/cases/04-quantum-tunneling.md) | [Algorithm](04-quantum-tunneling/algorithm.rs) · [Simulation](04-quantum-tunneling/simulation.rs) · [Analysis](04-quantum-tunneling/analysis.rs) | `potential_half` and `kinetic_step` set the two phase factors | `./physics run quantum-tunneling` | [Analysis and plots](../../results/advanced/04-quantum-tunneling/README.md) |
| [06 · brownian-motion](../../docs/cases/06-brownian-motion.md) | [Algorithm](06-brownian-motion/algorithm.rs) · [Simulation](06-brownian-motion/simulation.rs) · [Analysis](06-brownian-motion/analysis.rs) | `Ensemble::advance` updates two velocity ensembles | `./physics run brownian-motion` | [Analysis and plots](../../results/advanced/06-brownian-motion/README.md) |
| [08 · ising](../../docs/cases/08-ising.md) | [Algorithm](08-ising/algorithm.rs) · [Simulation](08-ising/simulation.rs) · [Analysis](08-ising/analysis.rs) | `Metropolis::accepts` uses the local energy change | `./physics run ising` | [Analysis and plots](../../results/advanced/08-ising/README.md) |
| [10 · lennard-jones](../../docs/cases/10-lennard-jones.md) | [Algorithm](10-lennard-jones/algorithm.rs) · [Simulation](10-lennard-jones/simulation.rs) · [Analysis](10-lennard-jones/analysis.rs) | `Fluid::velocity_verlet` evaluates forces after the drift | `./physics run lennard-jones` | [Analysis and plots](../../results/advanced/10-lennard-jones/README.md) |
