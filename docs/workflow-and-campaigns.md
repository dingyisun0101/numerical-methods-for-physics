# From a physical question to a campaign

[Project guide](README.md) · [Execution policy](execution.md) · [Ising example](cases/08-ising.md)

A **campaign** is a complete investigation of one scientific question. Each **Workflow study** has its own inputs, simulation, dependent analysis and final products. A control, a convergence check and an estimate can support the same objective. Read the estimates and the controls together to judge the answer. No study needs the files produced by another member. The [Workflow engine](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/1-overview.md) owns scheduling and capture.

The default experiment enlarges the spatial, temporal or ensemble resolution while preserving the physical observables. The compact profile uses the same objectives for rehearsal. Check discretization, drift and finite-size sensitivity before interpreting an estimate. Larger samples alone cannot remove systematic errors.

| Campaign | Scientific question | Independent studies |
| --- | --- | --- |
| `period-scaling` | How does the period depend on mass and spring stiffness, and how reliably can we measure it? | phase, convergence, stability, period-law |
| `wave-transport` | How does lattice dispersion determine wave propagation and the speed of a packet? | pulse, resolution, dispersion |
| `thermal-diffusion` | Can mode decay and pulse spreading recover the same diffusion law? | cooling, alternating, grid, relaxation, spreading |
| `barrier-transmission` | How do barrier width and incident energy control transmission of a wave packet? | scattering, free, free-spectrum, distance, refinement, attenuation, resonances |
| `tunnel-splitting` | Does the energy splitting predict the transfer period between wells? | transfer, box, refine, splitting |
| `particle-diffusion` | How do temperature and friction determine long-time diffusion after the ballistic regime? | crossover, step-bias, diffusion |
| `orbital-laws` | How accurately does a numerical orbit recover Kepler’s laws? | ellipse, integrators, periods |
| `critical-behavior` | Where is the Ising transition and which critical exponents can the finite lattices resolve? | magnet, enumeration, small-chains, scaling, field |
| `finite-plate-capacitance` | How does fringing change the dependence of capacitance on plate spacing? | fringing, uniform, harmonic, mesh, enclosure, spacing |
| `equation-of-state` | How does the pressure of a Lennard-Jones fluid vary with density and temperature? | liquid, equation-of-state |
| `self-diffusion` | Do displacement and velocity correlations give consistent self-diffusion estimates across box sizes? | conservation, transport |

## A working example

The oscillator [period-scaling campaign](../cases/01-harmonic-oscillator/campaigns/period-scaling/campaign.json) includes two numerical checks alongside the orbit and period measurements. Compare their [convergence parameters](../cases/01-harmonic-oscillator/campaigns/period-scaling/studies/convergence/wf_configs/parameters.json) and [stability parameters](../cases/01-harmonic-oscillator/campaigns/period-scaling/studies/stability/wf_configs/parameters.json). The first study holds physical time fixed in its analysis. The second holds the number of steps fixed.

```sh
./physics check harmonic-oscillator period-scaling
./physics check harmonic-oscillator period-scaling --study convergence
./physics run harmonic-oscillator period-scaling --study stability
```

```text
cases/01-harmonic-oscillator/
  src/
    model.rs
    state.rs
    analysis.rs
  campaigns/
    period-scaling/
      question.txt
      campaign.json
      studies/
        phase/wf_configs/
        convergence/wf_configs/
        stability/wf_configs/
        period-law/wf_configs/
```

Each study has a graph and a full parameter set. If present, `quick.json` replaces `parameters.json` only when the caller supplies `--quick`. Both profiles preserve the graph and the question. The launcher records the question, the scope of the run and the selected profile in the analysis inputs and report. The [launcher](../runner/src/launch.rs) copies the inputs, substitutes the compiled executable for `@runner@` and adds the runtime files. Workflow receives the three required documents per study, as described in its [project configuration guide](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/4-project-configuration.md).

| File | Contents |
| --- | --- |
| `study.json` | Scientific task graph, dependencies, seed, replicates, observables, recording schedule, verification and artifact roles |
| `parameters.json` | Scientific values and sweeps, including discretization or algorithm choices that affect the result |
| `runtime.json` | Resource budget, execution policy, interface, storage and bounded workspace |

At the campaign root, `campaign.json` specifies the [ordered members](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/rust/src/config/campaign.rs) by ID, contained input directory and linked runner. Its sibling `runtime.json` controls the campaign interface, storage and workspace. Each member owns its compute policy, including CPU or mixed execution. The engine runs one member to completion before starting the next. Parallelism is inside the active study.

## What a Workflow iteration records

The [oscillator](../runner/src/oscillator.rs) advances one time step per Workflow iteration. [Models 02–10](../runner/src/studies.rs) use one complete calculation per local sweep member. Their first observation records the parameters and seed. Their final observation adds the scalar diagnostics and sampled curves. Physical time, lattice sweeps and iteration residuals live inside those measurements. A long member must finish before its numerical results are recorded.

In the Ising [critical-behavior campaign](../cases/08-ising/campaigns/critical-behavior/campaign.json), the [scaling inputs](../cases/08-ising/campaigns/critical-behavior/studies/scaling/wf_configs/parameters.json) produce 252 simulation tasks and one analysis. The [field inputs](../cases/08-ising/campaigns/critical-behavior/studies/field/wf_configs/parameters.json) produce 144 simulations and a separate analysis. The temperature bracket is fixed in the file. No data dependency crosses the campaign boundary.

Each completed campaign produces an offline `index.html` and a machine-readable `answers.json` in `runs/results/<run-id>/`. The same command retains all the underlying tables and figures. For models 02–10 each export contains `-summary.json` with controls, seeds, measurements, execution details and fits, `-metrics.csv` with one scalar per row, `-samples.csv` with ordered pairs grouped by curve and `-figure.svg` with two selected panels. The zero-based `series` index links both tables to the summary. The chart may show a representative trajectory while the tables contain the complete sweep. Missing or degenerate fits can return `null`. A three-number linear fit gives slope, intercept and root-mean-square residual in the fitted coordinates. See the [oscillator guide](cases/01-harmonic-oscillator.md) for its time-resolved tables.

## How to design a fit

Suppose the question is whether the magnetization of a critical magnet decreases as a power of its linear size.

1. **Put the complete fit in one study.** Include all sizes, temperatures and independent chains needed by the analysis. Make them local simulation tasks or members within one shared global configuration. Give independent chains distinct seed identities.
2. **Declare the data flow.** A simulation phase records the required moments and time series. A dependent analysis phase checks equilibration, constructs estimates and fits the size dependence. Declare plots and fit tables as processed products.
3. **Respect dependency scope.** A global sweep expands the whole graph and a replicate repeats it with a separate seed scope. Ordinary analysis tasks see matching prerequisites. Use a local sweep for inputs that one fit must see together. To pool completed runs, bind their verified products explicitly in a separate analysis study. See [sweeps and replicates](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/7-parameter-sweeps-and-replicates.md) and [dependency selection](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/rust/src/task/dependencies/api.md).
4. **Plan any adaptive work in two passes.** Campaign inputs are [captured before the first member starts](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/target-architecture.md). If a pilot measurement determines the production temperature window, finish the pilot, record how the window was chosen, then author the production input. A later member cannot rely on a previous member rewriting its parameters.

## What readers should receive

Every reported parameter needs a definition, units, data range, fit model, estimate, uncertainty or numerical error, reference and a sensitivity check. Give each figure an underlying table with observation units and provenance. Report rejected or missing data and the rule that excluded them. Preserve the software revisions, input settings, precision, seed policy, study identity and recorded backend facts.

Input folders remain read-only during execution. Use a separate output destination and workspace. Analysis consumes [verified dependencies or recorded artifacts](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/9-python-analysis-and-visualization.md). A run that reaches engine readiness still needs a terminal outcome and scientific checks before its results can be cited.
