# From a physical question to a campaign

[Project guide](README.md) · [Execution policy](execution.md) · [Ising example](cases/08-ising.md)

A **study** is the unit of scientific analysis. A **campaign** runs an ordered list of complete studies. A project can offer several campaigns using the same numerical model. These are the conventions for the planned repository, based on the [Scientific Workflow overview](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/docs/guide/1-overview.md).

| Owner | Example from the Ising project |
| --- | --- |
| Scientific model | Spins, Hamiltonian, proposal order, acceptance probability and what one sweep means |
| Analysis code | Estimators, blocked uncertainties, crossing interpolation, fits and figures |
| Workflow study | Lattice sizes and temperatures, independent chains, phase dependencies, observation schedule, resource policy and output declarations |
| Campaign | Ordered studies for thermodynamics, scaling, correlations and field response |
| Scientific Workflow engine | Scheduling, capture, admission, recording, verified artifacts and run history |

A Monte Carlo sweep advances the model. A parameter sweep repeats an experiment with different inputs. Only the latter belongs to Workflow.

## Three ways to use a project

- **Demonstration** gives a small example with a short explanation of a visible effect.
- **Validation** checks exact or limiting cases, convergence and sensitivity to numerical settings.
- **Investigation** estimates a physical law or parameter and reports what limits its precision.

Timing and scaling measurements can have their own campaign. Keeping them separate lets a reader reproduce a physical result on a CPU without adopting a hardware benchmark.

## Planned layout

The following is a design example. The directories and runner have yet to be implemented.

```text
cases/08-ising/
  src/
  analysis/
  campaigns/
    demonstration/
    validation/
    critical-phenomena/
      campaign.json
      runtime.json
      studies/
        thermodynamics/wf_configs/
        finite-size-scaling/wf_configs/
        correlation-functions/wf_configs/
        field-response/wf_configs/
        critical-slowing-down/wf_configs/
```

Each study can run independently. Its `wf_configs/` directory contains three authored files, following [Workflow's project configuration guide](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/docs/guide/4-project-configuration.md).

| File | Contents |
| --- | --- |
| `study.json` | Scientific task graph, dependencies, seed, replicates, observables, recording schedule, verification and artifact roles |
| `parameters.json` | Scientific values and sweeps, including discretization or algorithm choices that affect the result |
| `runtime.json` | Resource budget, execution policy, interface, storage and bounded workspace |

At the campaign root, `campaign.json` specifies the [ordered members](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/rust/src/config/campaign.rs) by ID, contained input directory and linked runner. Its sibling `runtime.json` controls the campaign interface, storage and workspace. Each member owns its compute policy, including CPU or mixed execution. The engine runs one member to completion before starting the next. Parallelism is inside the active study.

## How to design a fit

Suppose the question is whether the magnetization of a critical magnet decreases as a power of its linear size.

1. **Put the complete fit in one study.** Include all sizes, temperatures and independent chains needed by the analysis. Make them local simulation tasks or members within one shared global configuration. Give independent chains distinct seed identities.
2. **Declare the data flow.** A simulation phase records the required moments and time series. A dependent analysis phase checks equilibration, constructs estimates and fits the size dependence. Declare plots and fit tables as processed products.
3. **Respect dependency scope.** A global sweep expands the whole graph and a replicate repeats it with a separate seed scope. Ordinary analysis tasks see matching prerequisites. Use a local sweep for inputs that one fit must see together. To pool completed runs, bind their verified products explicitly in a separate analysis study. See [sweeps and replicates](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/docs/guide/7-parameter-sweeps-and-replicates.md) and [dependency selection](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/rust/src/task/dependencies/api.md).
4. **Plan any adaptive work in two passes.** Campaign inputs are [captured before the first member starts](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/docs/target-architecture.md). If a pilot measurement determines the production temperature window, finish the pilot, record how the window was chosen, then author the production input. A later member cannot rely on a previous member rewriting its parameters.

## What readers should receive

Every reported parameter needs a definition, units, data range, fit model, estimate, uncertainty or numerical error, reference and a sensitivity check. Give each figure an underlying table with observation units and provenance. Report rejected or missing data and the rule that excluded them. Preserve the software revisions, input settings, precision, seed policy, study identity and recorded backend facts.

Input folders remain read-only during execution. Use a separate output destination and workspace. Analysis consumes [verified dependencies or recorded artifacts](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/docs/guide/9-python-analysis-and-visualization.md). A run that reaches engine readiness still needs a terminal outcome and scientific checks before its results can be cited.
