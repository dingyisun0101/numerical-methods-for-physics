# CPU and GPU execution

[Project guide](README.md) · [Study layout](workflow-and-campaigns.md) · [Capability map](suite.md)

Each default run requires an NVIDIA GPU and a CPU. The trajectory fails if either processor does no recorded numerical work or the GPU stage misses even one expected operation. Use `--cpu` on a machine without CUDA or to make a reference run. Both paths share scientific settings, precision and observation schedules.

```sh
./physics devices
./physics plan coupled-chain --study pulse --limit 3
./physics check coupled-chain --study pulse
./physics run harmonic-oscillator --cpu
./physics run harmonic-oscillator
./physics run heat-equation
./physics run coupled-chain --study pulse
./physics run quantum-tunneling --study free-spectrum --require-mixed
```

| Choice | Behavior |
| --- | --- |
| Default or `--require-mixed` | Require mixed execution in every simulation and calculation. No CPU fallback. |
| `--cpu` | Build and run the CPU reference without CUDA libraries. |
| `--precision f32` or `--precision f64` | Override the study precision for this invocation. |
| `--gpu` | Prefer CUDA with a CPU fallback if Workflow cannot grant a device. |
| `--require-gpu` | Require the model’s complete GPU stage. CPU operations are allowed and optional. |
| `--require-device` | Require successful GPU initialization and prefer CUDA. |
| `devices` | Report CPU capacity and visible CUDA devices. |
| `plan` | [Preview the rendered selections](workflow-and-campaigns.md#preview-the-effective-inputs) without executing a workload. |
| `check` | Validate the graph and its linked registrations without initializing a device or starting the experiment. |

The four GPU options and `--cpu` are mutually exclusive. Analysis programs run separately on CPU.

## Interpreting execution evidence

Workflow supplies the typed `WishboneReport` for the current task. Its
device and mode describe admission. Placement, completed host operations
and GPU dispatch counts describe observed mathematical work. Device setup,
transfers and readback cannot satisfy either processor requirement. The [model checks](../runner/src/backend.rs)
compare the names and counts of GPU operations with the expected scientific
steps, including replayed steps for oscillator restarts. An unrelated GPU
operation cannot substitute for a missing update. The serialized `usage`
fields stay flat for analysis and comparison tools.

## Choose precision

Set the top-level `"precision"` in a study's `wf_configs/study.json` to `"f32"` or `"f64"`. The default is `"f64"` when the key is absent. The setting applies to the entire study, including every point in a sweep. You can try another width without editing any files.

```sh
./physics check heat-equation --study alternating --precision f32
./physics run heat-equation --study alternating --precision f32
./physics run quantum-tunneling --quick --precision f32 --require-mixed
```

The command line overrides every selected study. The input files stay unchanged. Check the per-study `precision` in `answers.json`, the HTML report and each summary. The trajectory's `usage.precision` identifies the choice used by the executor. Switching widths changes the task reuse key. Restart a checkpoint with its original precision.

Study designs keep cross-trajectory analysis in `f64`. A single-precision run still evolves the state and evaluates within-model numerical reductions at `f32`. The oscillator computes its reference diagnostics at reporting precision. Counts, seeds and categorical choices keep their own representations. The [admission step](../runner/src/backend.rs) rejects incompatible accumulation or analysis settings. A rounded parameter that collapses a well, places a periapsis at the origin or moves a step to a stability boundary fails before integration.

Use double precision for the reference comparisons. Single precision changes roundoff, which can dominate a small splitting, a long integration or a solver's stopping target. The numerical checks account for the chosen width and record relevant error limits. The [capacitor](cases/09-capacitor.md) reports how many true residuals exceed the requested tolerance. Use the actual errors when interpreting a fit. A completed campaign alone does not establish convergence.

## Check for numerical GPU work

Read the study’s `-summary.json`. Each trajectory records the selected device, host operation count, dispatches and per-operation GPU counts in `usage` or, for the oscillator, `conditions.usage`. Each `gpu_stage` names the unit counted by `gpu_steps`. A sample, batch, time step and matrix application have different costs. Use the counts to verify coverage and wall time to compare speed.

| Model | One confirmed GPU stage | Work on CPU |
| --- | --- | --- |
| Oscillator | Spring force for each transition, including replay | Kick, drift, sample and checkpoint |
| Chain | One `stencil`, one `componentwise_addition` and one `linear_combination` per step across all pulse origins | Batched mode spectra and translation checks |
| Heat | Forward stencil or spectral multiplier at each step | Fourier transforms and reference checks |
| Wave packet | Three diagonal products and two complex transforms per step | Probability and phase diagnostics |
| Wells | Squared wavefunction components for every sampled profile | Midpoint propagation and ordered probability sums |
| Brownian motion | Thermal impulses for both ensembles per time step | Indexed draws and position update |
| Kepler | Squared velocities for up to 256 successive orbit points | Trajectory, conic fit and energy reduction |
| Ising | Squared magnetization and energy in batches of up to 256 configurations | Sequential flips or enumeration, ordered moment sums |
| Capacitor | Diagonal scaling and subtraction for each Laplacian application, including the true residual | Neighbor sums and conjugate-gradient iteration |
| Fluid | Both Verlet half-kicks, including warmup | Neighbor search, force evaluation and position drift |

The [runner](../runner/src/backend.rs) checks these counts before publishing each result. The [comparison tools](verification.md) independently reconstruct the counts from the exported settings, measurements and replay records. A default run asks Workflow for mixed placement and selects the GPU explicitly for the stages above. CPU analyses and small GPU dispatches can dominate elapsed time. These counts establish where work ran and make no speedup claim.

GPU execution requires the NVIDIA driver and CUDA 12 NVRTC. The wave packet also uses cuFFT at the selected precision.

For a system installation on the default loader path, no extra settings are needed. On Linux with an NVIDIA driver, the launcher also recognizes the following optional wheel installation in this repository. Install it once if CUDA 12 user libraries are missing.

```sh
python3 -m pip install --target target/cuda-runtime \
    nvidia-cuda-nvrtc-cu12==12.9.86 nvidia-cufft-cu12==11.4.1.4 nvidia-nvjitlink-cu12==12.9.86
./physics run quantum-tunneling --study free-spectrum --gpu
```

Workflow isolates workers from the parent library search path. For another CUDA installation you can supply trusted absolute library paths. Setting any of these variables disables project-local discovery. Adjust the names to the installed versions.

```sh
lib="/path/to/nvidia"
export PHYSICS_NVRTC="$lib/cuda_nvrtc/lib/libnvrtc.so.12"
export PHYSICS_NVRTC_BUILTINS="$lib/cuda_nvrtc/lib/libnvrtc-builtins.so.12.9"
export PHYSICS_CUFFT="$lib/cufft/lib/libcufft.so.11"
export PHYSICS_NVJITLINK="$lib/nvjitlink/lib/libnvJitLink.so.12"
./physics run quantum-tunneling --study free-spectrum --require-mixed
```

The launcher sets `WORKFLOW_RUNTIME_LIBRARIES` to the selected absolute library paths. Supplying this variable directly as a colon-separated list disables project-local discovery. Workflow captures the files in `reproduction/libraries` and restores their search path for workers. Compare CPU and GPU reports with the [verification procedure](verification.md). Use `--require-dispatch` on the comparison to require numerical GPU work.

## Resource ownership

The launcher uses the process-visible CPU count as the study budget. A CPU study can run independent tasks concurrently. In a mixed run each model receives a CPU allocation and device grant from Workflow. Workflow binds a Wishbone scope to each task and keeps that grant active during the numerical work. Each campaign runs its studies in order.

Use process affinity and a systemd scope to bound the whole command, including compilation. The launcher itself imposes no system RAM or GPU utilization limit. A device-memory budget inside Workflow constrains allocation. It cannot reserve physical memory against other applications.

## Local files and checks

The repository’s [sample results](../results/README.md) are curated full-size examples. The default output root for your own runs is `runs/`. Set `PHYSICS_OUTPUT` to choose another directory. Relative paths are resolved from the repository root. Workflow owns `store/` and `workspace/` and allows 2 GiB of disk workspace per study and 12 GiB at the campaign root. Campaigns capture all member executables before starting the first study. Leave room for captured software and the authoritative archive. The launcher waits for a completed outcome before copying verified processed products to `results/<run-id>/`. Open `index.html` there for linked numerical estimates, figures and tables. Keep `answers.json` for machine-readable results. Keep the archive for exact inputs, executable captures, raw observations and provenance. When comparing the two builds from a shared Cargo target directory, let the first command finish capturing its runner before building the other variant. Workflow rejects a binary that changes while it is being captured.

The launcher warns when the workspace filesystem already meets the pause threshold. Workflow monitors available space during execution. If the workspace filesystem reaches 95% usage, the study pauses with `disk_pressure`. Check space before a large campaign. To choose another filesystem, set `PHYSICS_OUTPUT` to a directory there. For example, if your home directory has capacity, run `PHYSICS_OUTPUT="$HOME/physics-runs" ./physics run ising`. Keep the same root for subsequent export or reuse. A temporary filesystem uses memory and can lose its data at reboot.

If you close a launcher after it prints a run ID, the independent Workflow engine can still finish. Use `./physics export RUN_ID` with that ID and the original `PHYSICS_OUTPUT` to recover the verified products after completion. The command refuses incomplete runs and existing result directories. It does not start another simulation.

Use these focused checks from the repository root. The all-features check compiles the CUDA path. Neither command runs an experiment.

```sh
cargo test --locked --workspace -- --test-threads=1
cargo clippy --locked --workspace --all-targets --all-features -- -D warnings
```

## Reuse completed tasks

Run a standalone study and copy the ID printed after `Workflow run` into the second command in place of `RUN_ID`.

```sh
./physics run harmonic-oscillator --study phase
./physics run harmonic-oscillator --study phase --reuse-from RUN_ID
```

Keep the same output root, build and inputs. The [launcher](../runner/src/launch.rs) calls `Project::reuse_from`. Workflow resolves the source execution in the archive. The source must be a standalone study with raw data available. Workflow [checks compatibility](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.23.0/docs/guide/11-reusing-results.md) for individual tasks. Tasks without a matching receipt run again. The new run gets its own ID and report. The launcher prints how many tasks Workflow reused. To identify them, inspect `store/<new-id>/records/status.json` under the output root. A reused task’s `output_directory` points into `reuse/<source-id>/`. The report follows the current run’s verified receipts so that archived products from incompatible tasks stay out of the results.

Use `export` to recover a completed report, `--reuse-from` to start a new run with compatible task results, and the [oscillator checkpoint](cases/01-harmonic-oscillator.md#checkpoint-control) to study how a numerical trajectory continues from an intermediate state.
