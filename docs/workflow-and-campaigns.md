# From a physical question to a campaign

[Project guide](README.md) · [Execution policy](execution.md) · [Ising example](cases/08-ising.md)

A **campaign** is a complete investigation of one scientific question. Each **Workflow study** has its own inputs, simulation or calculation, dependent analysis and final products. A control, a convergence check and an estimate can support the same objective. Read the estimates and the controls together to judge the answer. No study needs the files produced by another member. The [Workflow engine](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/docs/guide/1-overview.md) owns scheduling and capture.

The default experiment enlarges the spatial, temporal or ensemble resolution while preserving the physical observables. The compact profile uses the same objectives for rehearsal. Check discretization, drift and finite-size sensitivity before interpreting an estimate. Larger samples alone cannot remove systematic errors.

## Preview the effective inputs

Use the same model, objective, study, profile and precision for all three
commands. The launcher renders the same study graph, operational settings
and analysis objective for a preview, a linked check and a run.

```sh
./physics plan heat-equation --study grid --quick --phase simulate --limit 2
./physics check heat-equation --study grid --quick
./physics run heat-equation --study grid --quick
```

The quick grid has 18 numerical selections and one analysis program.
The preview above shows two rows. Use `--offset 2 --limit 2` for the next
page or omit the limit to see counts alone. Filters such as
`--workload heat-equation` apply before paging and leave totals intact.
A campaign shares one page across its studies in declaration order. If
a model has multiple objectives, the launcher returns a JSON object keyed
by objective, with one page per objective.

A preview reports requested placement. Neither preview nor check starts
a numerical task. Only a completed run can demonstrate accelerator work.
The generic Workflow CLI can inspect these templates with `--template`.
Use `./physics plan` to include the launcher's analysis metadata and
mixed placement policy.

## From configuration to analysis

The launcher adds the selected objective to the `analysis` section before
Workflow captures the study. The [calculation analysis program](../runner/src/studies.rs)
uses `TaskContext::decode_parameters("analysis")` to read the verified
selection into `Analysis`. The outer fields are strict. The objective
itself retains the model-specific JSON. A malformed study name is reported
at `/analysis/study`. The independent model libraries keep their existing
Serde settings and numerical validation.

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
2. **Construct the model.** Workflow calls [`Simulation::define` and `start`](../runner/src/oscillator.rs). The [backend adapter](../runner/src/backend.rs) binds the CPU or mixed grant and the [study precision](execution.md#choose-precision) to an execution context. The model resolves its real quantities together when it starts. The [oscillator](../cases/basic/01-harmonic-oscillator/src/simulation.rs) keeps typed Wishbone position and velocity scalars and derives time from completed steps. The model owns the evolving numerical state.
3. **Advance and observe.** One call to `advance` executes one physical time step. Workflow requests the `trajectory` stream every iteration and the `conditions` stream at the beginning and end. The study runs 2,600 steps per trajectory.
4. **Fit across the sweep.** The [analysis program](../runner/src/report.rs) reads the recorded trajectories through its Workflow dependencies. The [estimator](../cases/basic/01-harmonic-oscillator/src/analysis.rs) uses crossings to measure periods. The fit estimates the powers of mass and stiffness separately for each method and step size.
5. **Inspect the answer.** The [exporter](../runner/src/launch.rs) copies verified products from the completed archive. In the printed results directory, open `index.html` and compare the exponents with 0.5 and −0.5. Use `period-law-summary.json` to inspect the fits, `period-law-metrics.csv` for individual measurements and `period-law-samples.csv` for the trajectories.

Run `./physics run harmonic-oscillator` for the whole [period-scaling campaign](../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/campaign.json). The other studies show the orbit and test whether time-step error or instability could spoil the period measurement. They supply independent checks. The period fit uses its own trajectories. Compare the [convergence study](../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/convergence/wf_configs/parameters.json), which measures error at a common physical time, with the [stability study](../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/stability/wf_configs/parameters.json), which holds the step count fixed.

## Repeat a whole study or sweep one input

The [Brownian crossover graph](../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/crossover/wf_configs/study.json) illustrates the difference. Run `./physics run brownian-motion --study crossover`. Each of three replicates has its own seed and repeats these four phases.

| Phase | Reads | Produces |
| --- | --- | --- |
| `simulate` | Temperature, friction, time step and seed | Displacement and velocity curves from the same ensemble |
| `displacement` | Typed calculation result | A late-time slope estimate and the seed |
| `velocity` | Typed calculation result | A short-time correlation integral and the seed |
| `analyze` | The calculation and both branch results | A checked comparison and one set of report files per seed |

The two estimators have a common input and can run independently. The [analysis code](../runner/src/studies.rs) selects one result from each branch and checks both seeds. The report keeps three comparisons separate. The [diffusion study](../cases/advanced/06-brownian-motion/campaigns/particle-diffusion/studies/diffusion/wf_configs/parameters.json) uses a local sweep to put three seeds per friction and temperature into the same analysis. Both studies investigate one campaign question about diffusion.

The [oscillator control](cases/01-harmonic-oscillator.md#checkpoint-control) restores an intermediate numerical state during one simulation. [Workflow reuse](execution.md#reuse-completed-tasks) selects compatible completed tasks across runs. Both preserve the scientific objective.

## Where the inputs live

Every model has four source files. Start in `model.rs` for settings and validation.
Read `algorithm.rs` for the numerical step and `simulation.rs` for preparation
with the admitted executor. The model's `analysis.rs` compares observations.
For example, the [Ising analysis](../cases/advanced/08-ising/analysis.rs)
extracts exponents, while the [oscillator analysis](../cases/basic/01-harmonic-oscillator/src/analysis.rs)
checks the matched grids and fits the period law. The runner decodes recordings
and writes reports. The oscillator is packaged separately, so its files live
under `src/`.

```text
cases/basic/01-harmonic-oscillator/
  src/
    model.rs
    algorithm.rs
    simulation.rs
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

Each study has a graph and a full parameter set.

The `design` section in [relaxation](../cases/basic/03-heat-equation/campaigns/thermal-diffusion/studies/relaxation/wf_configs/study.json) identifies the Fourier mode as the predictor. The [grid study](../cases/basic/03-heat-equation/campaigns/thermal-diffusion/studies/grid/wf_configs/study.json) holds the mode fixed. Both measure diffusivity, and only the first estimates a dynamic exponent. The [Kepler comparison](../cases/basic/07-kepler/analysis.rs) likewise requires distinct imposed orbital axes before fitting a period law. Numerical perturbations of a fitted axis do not supply independent experimental settings.

`design.variables` assigns one role per input. `design.quantities` gives the unit and estimator for each featured quantity. The runner checks that it can honor the precision policy before starting. Native state and its update follow `precision`, and `analysis_precision` is `f64` for comparisons of completed runs. The oscillator also evaluates reference diagnostics at reporting precision. This suite does not offer arbitrary mixed precision within an update.

The exported summary and `answers.json` preserve the design. Calculation summaries keep exact integer `counts`, Boolean `flags` and reasons for `unresolved` measurements alongside numerical `metrics`. Some counts also appear as coordinates in the numerical table. Use the integer record when equality is important. An absent diagnostic may be inapplicable, such as a Fourier multiplier for a spreading pulse. A null fitted exponent indicates an unavailable estimate.

The top-level `precision` in `study.json` belongs to the graph. Changing it leaves the equations and physical parameters intact. If present, `quick.json` replaces `parameters.json` only when the caller supplies `--quick`. Both profiles preserve the graph and the question. The launcher records the question, the scope of the run and the selected profile in the analysis inputs and report. The [launcher](../runner/src/launch.rs) calls Workflow’s [Project builder](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/rust/src/project/api.md) to copy the inputs, substitute the linked executable for `@runner@` and add runtime files. The linked check lists each member’s threads, replicates, counts per graph and requested placements. `CheckReport::numerical_tasks()` includes all replicates and excludes analysis programs. Workflow receives the three required documents per study, as described in its [project configuration guide](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/docs/guide/4-project-configuration.md).

| File | Contents |
| --- | --- |
| `study.json` | Question, input roles, measurement conventions, precision policy, scientific task graph, dependencies, seed, replicates, observables, recording schedule, verification and artifact roles |
| `parameters.json` | Scientific values and sweeps, including discretization or algorithm choices that affect the result |
| `runtime.json` | Resource budget, execution policy, interface, storage and bounded workspace |

At the campaign root, `campaign.json` specifies the [ordered members](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/rust/src/config/campaign.rs) by ID, contained input directory and linked runner. Its sibling `runtime.json` controls the campaign interface, storage and workspace. Each member owns its compute policy, including CPU or mixed execution. The engine runs one member to completion before starting the next. Parallelism is inside the active study.

## When to use a simulation or a calculation

Use a simulation when the study controls the observation schedule. The [oscillator](../runner/src/oscillator.rs) advances one physical step per iteration. Workflow requests a trajectory at every iteration and a separate conditions record at the beginning and end.

Use a calculation when the model produces a complete result. Open the [uniform capacitor study](../cases/basic/09-capacitor/campaigns/finite-plate-capacitance/studies/uniform/wf_configs/study.json). Its task uses `{"calculation":"capacitor"}`. The same key selects the scientific parameters. A conjugate-gradient iteration is an internal solver coordinate. Its residual history belongs in the returned data.

The [calculation adapter](../runner/src/studies.rs) returns controls, the resolved seed, scalar diagnostics, curves and execution evidence. Analysis iterates over `dependencies().calculations().execution_unit(model)` and verifies each result with `result::<Observation>()`. The runner passes `task::progress` as a callback and drives each advanced solve with `task::Bounded`. Each solve yields after complete numerical blocks, allowing Workflow to report progress or cancel between blocks. Only a complete result is published. The phase name `simulate` stays stable to preserve graph and seed identities.

Schema 3 uses fresh v4 task receipts. Keep historical runs in their original archives and use the corresponding runner to inspect them. A portable numerical checkpoint and a reusable task receipt have separate compatibility checks.

In the Ising [critical-behavior campaign](../cases/advanced/08-ising/campaigns/critical-behavior/campaign.json), the [scaling inputs](../cases/advanced/08-ising/campaigns/critical-behavior/studies/scaling/wf_configs/parameters.json) produce 252 calculation tasks and one analysis. The [field inputs](../cases/advanced/08-ising/campaigns/critical-behavior/studies/field/wf_configs/parameters.json) produce 144 calculations and a separate analysis. The temperature bracket is fixed in the file. No data dependency crosses the campaign boundary.

Each completed campaign produces an offline `index.html` and a machine-readable `answers.json` in `runs/results/<run-id>/`. The same command retains all the underlying tables and figures. For models 02–10 each export contains `-summary.json` with controls, seeds, measurements, execution details and fits, `-metrics.csv` with one scalar per row, `-samples.csv` with ordered pairs grouped by curve and `-figure.svg` with two selected panels. The zero-based `series` index links both tables to the summary. The chart may show a representative trajectory while the tables contain the complete sweep. Missing or degenerate fits can return `null`. A three-number linear fit gives slope, intercept and root-mean-square residual in the fitted coordinates. See the [oscillator guide](cases/01-harmonic-oscillator.md) for its time-resolved tables.

## How to design a fit

Suppose the question is whether the magnetization of a critical magnet decreases as a power of its linear size.

1. **Put the complete fit in one study.** Include all sizes, temperatures and independent chains needed by the analysis. Make them local calculation tasks or members within one shared global configuration. Give independent chains distinct seed identities.
2. **Declare the data flow.** Each calculation returns moments and sampled series. A dependent analysis phase checks equilibration, constructs estimates and fits the size dependence. Declare plots and fit tables as processed products.
3. **Respect dependency scope.** A global sweep expands the whole graph and a replicate repeats it with a separate seed scope. Ordinary analysis tasks see matching prerequisites. Use a local sweep for inputs that one fit must see together. To pool completed runs, bind their verified products explicitly in a separate analysis study. See [sweeps and replicates](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/docs/guide/7-parameter-sweeps-and-replicates.md) and [dependency selection](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/rust/src/task/dependencies/api.md).
4. **Plan any adaptive work in two passes.** Campaign inputs are [captured before the first member starts](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/docs/target-architecture.md). If a pilot measurement determines the production temperature window, finish the pilot, record how the window was chosen, then author the production input. A later member cannot rely on a previous member rewriting its parameters.

## What readers should receive

Every reported parameter needs a definition, units, data range, fit model, estimate, uncertainty or numerical error, reference and a sensitivity check. Give each figure an underlying table with observation units and provenance. Report rejected or missing data and the rule that excluded them. Preserve the software revisions, input settings, precision, seed policy, study identity and recorded backend facts.

Input folders remain read-only during execution. Use a separate output destination and workspace. Analysis consumes [verified dependencies or recorded artifacts](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/docs/guide/9-python-analysis-and-visualization.md). A run that reaches engine readiness still needs a terminal outcome and scientific checks before its results can be cited.
