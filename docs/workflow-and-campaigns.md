# From a physical question to a campaign

[Project guide](README.md) · [Execution policy](execution.md) · [Ising example](cases/08-ising.md)

A **campaign** is a complete investigation of one scientific question. Each **Workflow study** has its own inputs, simulation, dependent analysis and final products. A control, a convergence check and an estimate can support the same objective. Read the estimates and the controls together to judge the answer. No study needs the files produced by another member. The [Workflow engine](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/1-overview.md) owns scheduling and capture.

The default experiment enlarges the spatial, temporal or ensemble resolution while preserving the physical observables. The compact profile uses the same objectives for rehearsal. Check discretization, drift and finite-size sensitivity before interpreting an estimate. Larger samples alone cannot remove systematic errors.

## Campaigns by case group

### Basic usage

| Campaign | Scientific question | Independent studies |
| --- | --- | --- |
| `period-scaling` | How does the period depend on mass and spring stiffness, and how reliably can we measure it? | phase, convergence, stability, period-law |
| `orbital-laws` | How accurately does a numerical orbit recover Kepler’s laws? | ellipse, integrators, periods |
| `thermal-diffusion` | Can mode decay and pulse spreading recover the same diffusion law? | cooling, alternating, grid, relaxation, spreading |
| `tunnel-splitting` | Does the energy splitting predict the transfer period between wells? | transfer, box, refine, splitting |
| `finite-plate-capacitance` | How does fringing change the dependence of capacitance on plate spacing? | fringing, uniform, harmonic, mesh, enclosure, spacing |

### Advanced usage

| Campaign | Scientific question | Independent studies |
| --- | --- | --- |
| `wave-transport` | How does lattice dispersion determine wave propagation and the speed of a packet? | pulse, resolution, dispersion |
| `barrier-transmission` | How do barrier width and incident energy control transmission of a wave packet? | scattering, free, free-spectrum, distance, refinement, attenuation, resonances |
| `particle-diffusion` | How do temperature and friction determine long-time diffusion after the ballistic regime? | crossover, step-bias, diffusion |
| `critical-behavior` | Where is the Ising transition and which critical exponents can the finite lattices resolve? | magnet, enumeration, small-chains, scaling, field |
| `equation-of-state` | How does the pressure of a Lennard-Jones fluid vary with density and temperature? | liquid, equation-of-state |
| `self-diffusion` | Do displacement and velocity correlations give consistent self-diffusion estimates across box sizes? | conservation, transport |

## Follow the oscillator from inputs to fit

Use the `period-law` study to see which work belongs to each library. The first command checks the compact plan. The second runs it and exports the results.

```sh
./physics check harmonic-oscillator --study period-law --quick
./physics run harmonic-oscillator --study period-law --quick
```

1. **Choose the measurements.** The [compact inputs](../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/period-law/wf_configs/quick.json) cross two integration methods, three masses, three stiffnesses and two step sizes. The [study graph](../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/period-law/wf_configs/study.json) gives Workflow 36 simulations and one dependent analysis. The [full inputs](../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/period-law/wf_configs/parameters.json) increase this to 144 simulations and one analysis.
2. **Construct the model.** Workflow calls [`Simulation::define` and `start`](../runner/src/oscillator.rs). The [backend adapter](../runner/src/backend.rs) binds the CPU or mixed grant to an execution context. The [oscillator](../cases/basic/01-harmonic-oscillator/src/state.rs) declares particles, a spring and a clock, then prepares and instantiates a transition. The model owns the evolving numerical state.
3. **Advance and observe.** One call to `advance` executes one physical time step. Workflow requests the `trajectory` stream every iteration and the `conditions` stream at the beginning and end. The study runs 2,600 steps per trajectory.
4. **Fit across the sweep.** The [analysis program](../runner/src/report.rs) reads the recorded trajectories through its Workflow dependencies. The [estimator](../cases/basic/01-harmonic-oscillator/src/analysis.rs) uses crossings to measure periods. The fit estimates the powers of mass and stiffness separately for each method and step size.
5. **Inspect the answer.** The [exporter](../runner/src/launch.rs) copies verified products from the completed archive. In the printed results directory, open `index.html` and compare the exponents with 0.5 and −0.5. Use `period-law-summary.json` to inspect the fits, `period-law-metrics.csv` for individual measurements and `period-law-samples.csv` for the trajectories.

Run `./physics run harmonic-oscillator` for the whole [period-scaling campaign](../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/campaign.json). The other studies show the orbit and test whether time-step error or instability could spoil the period measurement. They supply independent checks. The period fit uses its own trajectories. Compare the [convergence study](../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/convergence/wf_configs/parameters.json), which measures error at a common physical time, with the [stability study](../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/stability/wf_configs/parameters.json), which holds the step count fixed.

## Repeat a whole study or sweep one input

The [Brownian crossover graph](../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/crossover/wf_configs/study.json) illustrates the difference. Run `./physics run brownian-motion --study crossover`. Each of three replicates has its own seed and repeats these four phases.

| Phase | Reads | Produces |
| --- | --- | --- |
| `simulate` | Temperature, friction, time step and seed | Displacement and velocity curves from the same ensemble |
| `displacement` | Simulation recording | A late-time slope estimate and the seed |
| `velocity` | Simulation recording | A short-time correlation integral and the seed |
| `analyze` | The recording and both branch results | A checked comparison and one set of report files per seed |

The two estimators have a common input and can run independently. The [analysis code](../runner/src/studies.rs) selects one result from each branch and checks both seeds. The report keeps three comparisons separate. In contrast, the [diffusion study](../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/diffusion/wf_configs/parameters.json) uses a local sweep to put three seeds per friction and temperature into the same analysis. Both studies investigate one campaign question about diffusion.

The [oscillator control](cases/01-harmonic-oscillator.md#checkpoint-control) restores an intermediate numerical state during one simulation. [Workflow reuse](execution.md#reuse-completed-tasks) selects compatible completed tasks across runs. Both preserve the scientific objective.

## Where the inputs live

```text
cases/basic/01-harmonic-oscillator/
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

In the Ising [critical-behavior campaign](../cases/advanced/08-ising/campaigns/critical-behavior/campaign.json), the [scaling inputs](../cases/advanced/08-ising/campaigns/critical-behavior/studies/scaling/wf_configs/parameters.json) produce 252 simulation tasks and one analysis. The [field inputs](../cases/advanced/08-ising/campaigns/critical-behavior/studies/field/wf_configs/parameters.json) produce 144 simulations and a separate analysis. The temperature bracket is fixed in the file. No data dependency crosses the campaign boundary.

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
