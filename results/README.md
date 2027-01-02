# Sample results

[Project guide](../docs/README.md) · [Run a model](../README.md#run-any-model) · [CPU and GPU checks](../docs/verification.md)

Explore measured results for all ten models and eleven scientific objectives. Each page explains a finding, shows a plot and links to the measurement tables and fits. The examples use the full CPU profile in the reduced units defined by each model. The [verification report](../docs/verification.md) describes the separate matched CUDA runs.

## Basic usage

| Analysis and plots | Question |
| --- | --- |
| [Harmonic oscillator](basic/01-harmonic-oscillator/README.md) | Does a correct period guarantee a stable orbit? |
| [Kepler orbits](basic/07-kepler/README.md) | How does the measured period scale with orbit size? |
| [Heat equation](basic/03-heat-equation/README.md) | When does an alternating temperature pattern grow? |
| [Quantum wells](basic/05-quantum-wells/README.md) | Can a stationary calculation predict a transfer time? |
| [Finite capacitor](basic/09-capacitor/README.md) | How does fringing affect the spacing law? |

## Advanced usage

| Analysis and plots | Question |
| --- | --- |
| [Coupled chain](advanced/02-coupled-chain/README.md) | Does translating the source change the wave? |
| [Quantum tunneling](advanced/04-quantum-tunneling/README.md) | How does packet width affect the transmission peak? |
| [Brownian motion](advanced/06-brownian-motion/README.md) | How much does the observation window change diffusion estimates? |
| [Ising model](advanced/08-ising/README.md) | How well can finite lattices resolve critical exponents? |
| [Lennard-Jones fluid](advanced/10-lennard-jones/README.md) | What do the pressure and transport campaigns measure? |

## Reading the files

- Each study CSV combines the simulation inputs and measured quantities, with one row per series. Integer counts and true or false flags preserve their scientific roles. The strip geometry has no exact reference potential and omits that error column. Read the seed column as an integer or text to preserve every digit. Each Brownian crossover replicate has its own files.
- Each SVG is the figure exported by the corresponding study. Some figures illustrate one trajectory from a larger sweep. Use the full table for comparisons across parameters.
- Each `estimates.json` records the source run ID, study, experimental design, simulation precision, number of series, estimates, unresolved measurements and fit diagnostics. The values are copied from the reports at the precision they recorded.
- Selected `-samples.csv` files include time histories. The commands on each page regenerate complete curves, including those too large to include here. New report directories go under `runs/results/` by default and leave these examples untouched.

## Measurement history

The archived Wishbone `4695c8d` [quick comparisons](../docs/verification.md#quick-campaign-verification-with-required-mixed-execution) cover all 11 campaigns with required mixed execution. The [single-precision](reference/wishbone-4695c8d-quick-f32.json) and [double-precision](reference/wishbone-4695c8d-quick-f64.json) records give host operations and GPU dispatches for both policies. The full CPU examples above retain their original sources.

The [Workflow 0.23 full comparison](reference/workflow-023-full-f64.json) identifies the CPU runs behind these samples and their paired CUDA-enabled runs. The [quick comparison](reference/workflow-023-quick-f64.json) covers the smaller systems in the model guides. The single-precision [full](reference/workflow-023-full-f32.json) and [quick](reference/workflow-023-quick-f32.json) records cover the same studies. See the [measurement checks](../docs/verification.md#scientific-values-and-study-design) and [precision limits](../docs/verification.md#interpretation).

The [ownership refactor checks](../docs/verification.md#checking-the-ownership-refactor) document the earlier shared input records, stencils and direct solvers. The single-precision empty-box comparison includes an independent discrete-spectrum check.

The [Workflow 0.22.1 comparison](../docs/verification.md#named-state-and-deferred-precision) repeats all profiles and both precisions after separating model equations from simulation setup. The saved data, plots and reported estimates are unchanged.

The Workflow 0.22 results remain available for the [full double](reference/workflow-022-full-f64.json), [quick double](reference/workflow-022-quick-f64.json), [full single](reference/workflow-022-full-f32.json) and [quick single](reference/workflow-022-quick-f32.json) runs.

The [heat site rule comparison](reference/heat-site-rule.json) tracks CUDA execution by integration method. Forward Euler runs on the device while midpoint and exact Fourier propagation stay on the CPU. The [heat checks](../docs/verification.md#forward-euler-heat-diffusion) cover both widths and both profiles.

The [chain site rule comparison](reference/chain-site-rules.json) covers the newer `cuda-site-stencil` provider. The chain tables, plots and final numbers reproduce the archived results at both precisions. See the [verification notes](../docs/verification.md#coupled-chain-on-the-shared-site-stencil).

The previous Workflow 0.21 [full](reference/workflow-021-full.json) and [compact](reference/workflow-021-quick.json) comparisons remain available. The preceding schema 3 implementation has separate [full](reference/schema3-full.json) and [quick](reference/schema3-quick.json) comparisons.

The [original full runs](reference/full.json), [five study upgrades](reference/upgrades.json) and [original compact runs](reference/verification.json) document earlier implementations. Their [historical analysis](../docs/verification-legacy.md) uses a different GPU counter.
