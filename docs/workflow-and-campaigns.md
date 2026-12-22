# From a physical question to a campaign

[Project guide](README.md) · [Execution policy](execution.md) · [Ising example](cases/08-ising.md)

A **study** is the unit of scientific analysis. A **campaign** runs an ordered list of complete studies. A project can offer several campaigns using the same numerical model. The layout follows the [Scientific Workflow overview](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/1-overview.md).

| Owner | Example from the Ising project |
| --- | --- |
| Scientific model | Spins, Hamiltonian, proposal order, acceptance probability and what one sweep means |
| Analysis code | Estimators, replica jackknife errors, crossing interpolation, fits and figures |
| Workflow study | Lattice sizes and temperatures, independent chains, phase dependencies, observation schedule, resource policy and output declarations |
| Campaign | Ordered `scaling` and `field` studies in the investigation campaign |
| Scientific Workflow engine | Scheduling, capture, admission, recording, verified artifacts and run history |

A Monte Carlo sweep advances the model. A parameter sweep repeats an experiment with different inputs. Only the latter belongs to Workflow.

## Three ways to use a project

- **Demonstration** gives a small example with a short explanation of a visible effect.
- **Validation** checks exact or limiting cases, convergence and sensitivity to numerical settings.
- **Investigation** estimates a physical law or parameter and reports what limits its precision.

Timing and scaling measurements can have their own campaign. Keeping them separate lets a reader reproduce a physical result on a CPU without adopting a hardware benchmark.

## A working example

The oscillator [validation campaign](../cases/01-harmonic-oscillator/campaigns/validation/campaign.json) lists two independent studies. Compare their [convergence parameters](../cases/01-harmonic-oscillator/campaigns/validation/studies/convergence/wf_configs/parameters.json) and [stability parameters](../cases/01-harmonic-oscillator/campaigns/validation/studies/stability/wf_configs/parameters.json). The first study holds physical time fixed in its analysis. The second holds the number of steps fixed.

```sh
./physics check harmonic-oscillator validation
./physics check harmonic-oscillator validation --study convergence
./physics run harmonic-oscillator validation --study stability
```

```text
cases/01-harmonic-oscillator/
  src/
    model.rs
    state.rs
    analysis.rs
  campaigns/
    demonstration/
    validation/
      campaign.json
      studies/
        convergence/wf_configs/
        stability/wf_configs/
    investigation/
```

Each study has two authored files. The [launcher](../runner/src/launch.rs) copies the inputs, substitutes the compiled executable for `@runner@` and adds the runtime files. Workflow receives the three required documents per study, as described in its [project configuration guide](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/4-project-configuration.md).

| File | Contents |
| --- | --- |
| `study.json` | Scientific task graph, dependencies, seed, replicates, observables, recording schedule, verification and artifact roles |
| `parameters.json` | Scientific values and sweeps, including discretization or algorithm choices that affect the result |
| `runtime.json` | Resource budget, execution policy, interface, storage and bounded workspace |

At the campaign root, `campaign.json` specifies the [ordered members](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/rust/src/config/campaign.rs) by ID, contained input directory and linked runner. Its sibling `runtime.json` controls the campaign interface, storage and workspace. Each member owns its compute policy, including CPU or mixed execution. The engine runs one member to completion before starting the next. Parallelism is inside the active study.

## What a Workflow iteration records

The [oscillator](../runner/src/oscillator.rs) advances one time step per Workflow iteration. [Models 02–10](../runner/src/studies.rs) use one complete calculation per local sweep member. Their first observation records the parameters and seed. Their final observation adds the scalar diagnostics and sampled curves. Physical time, lattice sweeps and iteration residuals live inside those measurements. A long member must finish before its numerical results are recorded.

In the Ising [investigation](../cases/08-ising/campaigns/investigation/campaign.json), the [scaling inputs](../cases/08-ising/campaigns/investigation/studies/scaling/wf_configs/parameters.json) produce 140 simulation tasks and one analysis. The [field inputs](../cases/08-ising/campaigns/investigation/studies/field/wf_configs/parameters.json) produce 144 simulations and a separate analysis. The temperature bracket is fixed in the file. No data dependency crosses the campaign boundary.

For models 02–10 each export contains `-summary.json` with controls, seeds, measurements, execution details and fits, `-metrics.csv` with one scalar per row, `-samples.csv` with ordered pairs grouped by curve and `-figure.svg` with two selected panels. The zero-based `series` index links both tables to the summary. The chart may show a representative trajectory while the tables contain the complete sweep. Missing or degenerate fits can return `null`. A three-number linear fit gives slope, intercept and root-mean-square residual in the fitted coordinates. See the [oscillator guide](cases/01-harmonic-oscillator.md) for its time-resolved tables.

## How to design a fit

Suppose the question is whether the magnetization of a critical magnet decreases as a power of its linear size.

1. **Put the complete fit in one study.** Include all sizes, temperatures and independent chains needed by the analysis. Make them local simulation tasks or members within one shared global configuration. Give independent chains distinct seed identities.
2. **Declare the data flow.** A simulation phase records the required moments and time series. A dependent analysis phase checks equilibration, constructs estimates and fits the size dependence. Declare plots and fit tables as processed products.
3. **Respect dependency scope.** A global sweep expands the whole graph and a replicate repeats it with a separate seed scope. Ordinary analysis tasks see matching prerequisites. Use a local sweep for inputs that one fit must see together. To pool completed runs, bind their verified products explicitly in a separate analysis study. See [sweeps and replicates](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/7-parameter-sweeps-and-replicates.md) and [dependency selection](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/rust/src/task/dependencies/api.md).
4. **Plan any adaptive work in two passes.** Campaign inputs are [captured before the first member starts](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/target-architecture.md). If a pilot measurement determines the production temperature window, finish the pilot, record how the window was chosen, then author the production input. A later member cannot rely on a previous member rewriting its parameters.

## What readers should receive

Every reported parameter needs a definition, units, data range, fit model, estimate, uncertainty or numerical error, reference and a sensitivity check. Give each figure an underlying table with observation units and provenance. Report rejected or missing data and the rule that excluded them. Preserve the software revisions, input settings, precision, seed policy, study identity and recorded backend facts.

Input folders remain read-only during execution. Use a separate output destination and workspace. Analysis consumes [verified dependencies or recorded artifacts](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/9-python-analysis-and-visualization.md). A run that reaches engine readiness still needs a terminal outcome and scientific checks before its results can be cited.
