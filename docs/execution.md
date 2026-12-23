# CPU and GPU execution

[Project guide](README.md) · [Study layout](workflow-and-campaigns.md) · [Capability map](suite.md)

The [launcher](../physics) supports all ten models. The same study inputs, precision and observation schedules apply on CPU and in mixed mode.

```sh
./physics devices
./physics check harmonic-oscillator --study stability --gpu
./physics run harmonic-oscillator
./physics run harmonic-oscillator --gpu
./physics run quantum-tunneling --study free-spectrum --require-gpu
./physics run coupled-chain --study pulse --require-gpu
```

| Choice | Behavior |
| --- | --- |
| Default | CPU execution. No CUDA initialization is required. |
| `--gpu` | Request automatic mixed CPU/CUDA placement. Explain any fallback when no accelerator is available. |
| `--require-gpu` | Require successful initialization of an eligible GPU. Individual operations may still run on the CPU. |
| `devices` | Show build support and detected device identities and capabilities. Detection alone gives no evidence of numerical work. |

The launcher selects the Cargo `cuda` feature for `devices` and either GPU flag. Cargo builds the selected variant as needed. A CUDA build error stops the command. With `--gpu`, a successful build can still fall back to CPU during device initialization. The CPU build sets both the study thread budget and the simulation phase concurrency limit to the process-visible CPU capacity. Workflow can therefore schedule several independent trajectories together. Each native simulation has a bounded grant. For example, `taskset -c 0-8 ./physics run ising` exposes logical CPUs 0 through 8 on Linux systems where those CPU IDs are available. CUDA-enabled studies request exclusive access to that CPU budget during backend admission. Use process affinity or a systemd scope to constrain the entire command, including compilation. The launcher does not reserve RAM or set a GPU utilization target. The current accelerator backend is NVIDIA CUDA.

`check` validates the plan without launching simulations or initializing the requested device. This includes `check ... --require-gpu`. Strict device admission happens at execution. For example, the particle Euler update is a CPU callback even with an admitted GPU.

## Check for numerical GPU work

Start with `./physics devices`. A CUDA build needs a compatible NVIDIA driver and runtime. The `free-spectrum` study retains forward and inverse transforms over 131,072 complex values for 256 steps in the full profile. It also needs a loadable double-precision cuFFT provider for the measured GPU path. The chain’s `pulse` study batches 128 source positions in a dense spring update. Use a loadable cuBLAS provider for the matrix products. System installations on the default loader path need no extra setting.

Workflow sets each worker's library search path to its captured linked libraries. A library available only through the parent shell's `LD_LIBRARY_PATH` can be missed by dynamic loading. If needed, set `PHYSICS_CUFFT` for the wave packet or `PHYSICS_CUBLAS` for the chain. Use an absolute path to a trusted local shared library. The launcher preloads that library for the GPU invocation. Replace the sample path with your own.

```sh
PHYSICS_CUFFT=/opt/cuda/lib64/libcufft.so.11 ./physics run quantum-tunneling --study free-spectrum --require-gpu
PHYSICS_CUBLAS=/opt/cuda/lib64/libcublas.so.12 ./physics run coupled-chain --study pulse --require-gpu
```

Check the exported `execution.gpu_launches` and the per-series upload and download counts. For a repeatable comparison see the [verification procedure](verification.md). This option only selects a library for the process. It does not impose a GPU utilization limit.

## Local files and checks

The repository’s [sample results](../results/README.md) are curated full-size examples. The default output root for your own runs is `runs/`. Set `PHYSICS_OUTPUT` to choose another directory. Relative paths are resolved from the repository root. Workflow owns `store/` and `workspace/` and allows 2 GiB of disk workspace per study and 12 GiB at the campaign root. Campaigns capture all member executables before starting the first study. Leave room for captured software and the authoritative archive. The launcher waits for a completed outcome before copying verified processed products to `results/<run-id>/`. Open `index.html` there for linked numerical estimates, figures and tables. Keep `answers.json` for machine-readable results. Keep the archive for exact inputs, executable captures, raw observations and provenance. When comparing the two builds from a shared Cargo target directory, let the first command finish capturing its runner before building the other variant. Workflow rejects a binary that changes while it is being captured.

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

Keep the same output root, build and inputs. The [launcher](../runner/src/launch.rs) resolves the source execution in the archive and passes a `reuse_from` entry to Workflow. The source must be a standalone study with raw data available. Workflow [checks compatibility](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/guide/11-reusing-results.md) for individual tasks. Tasks without a matching receipt run again. The new run gets its own ID and report. The launcher prints how many tasks Workflow reused. To identify them, inspect `store/<new-id>/records/status.json` under the output root. A reused task’s `output_directory` points into `reuse/<source-id>/`. The report follows the current run’s verified receipts so that archived products from incompatible tasks stay out of the results.

Use `export` to recover a completed report, `--reuse-from` to start a new run with compatible task results, and the [oscillator checkpoint](cases/01-harmonic-oscillator.md#checkpoint-control) to study how a numerical trajectory continues from an intermediate state.

## How the request reaches a study

The launcher renders each study's runtime settings in a temporary input folder. It leaves the authored files unchanged. Workflow captures the effective settings before execution. At campaign launch each member receives the selected policy. The campaign's own runtime file has no compute setting.

This fragment shows the **study** `wf_configs/runtime.json` setting for `--gpu`. A real study also needs a thread budget, interface, storage and workspace.

```json
{
  "compute": {
    "mode": "auto",
    "execution": {
      "mode": "mixed",
      "require_gpu": false
    }
  }
}
```

The outer `mode` controls Workflow's CPU allocation policy. The inner `mode` selects the backend policy. Omitting `execution` selects CPU. Setting `require_gpu` to `true` requests strict initialization. An optional stable `gpu_device` identity and positive `gpu_memory_limit_bytes` belong inside the mixed policy. The limit applies to staged payloads and does not reserve physical memory against other processes.

GPU-capable simulations must use Workflow's `BackendManaged` registration. This requires the full process-visible CPU budget, including in CPU mode for that registration. `BackendManagedNativeCpu` permits a bounded native CPU allocation and receives no GPU token. A runtime flag cannot turn that registration into a device-capable one. See the [backend contract](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/docs/backend-execution.md), [budget checks](https://github.com/dingyisun0101/Scientific-Workflow/blob/c6333a2bdc8e587ad6faac2a40a30de05e92ea62/rust/src/study/compilation.rs) and [working staged adapter](https://github.com/dingyisun0101/staged-compute/blob/d361b55213554dcfa61c9f927cf4163f3617355c/tests/consumer/src/workflow/unit.rs).

## What to show after execution

Record the requested mode, build features, device identity or fallback diagnostic, precision, task size, CPU capacity and scientific outcome. Compare [execution reports](https://github.com/dingyisun0101/staged-compute/blob/d361b55213554dcfa61c9f927cf4163f3617355c/src/execution/configuration.rs) before and after the numerical workload. Show changes in GPU launch callbacks, uploads, downloads, transferred bytes and synchronization time separately from device setup or verification.

- **GPU initialized, zero numerical dispatches** means the numerical work stayed on the CPU. Say this explicitly.
- **Positive dispatch count** establishes some accelerator work. The count alone says nothing about speedup or the fraction of work offloaded.
- **Failure after placement** must remain visible. A silent retry could hide a numerical or resource error.

The [placement guide](https://github.com/dingyisun0101/staged-math/blob/0a6b7c973cf6fc6346885791aaa1775e1fabaaa4/docs/GPU.md) explains the costs of setup, data movement and repeated operations. The wave-packet study is a useful device check. A small teaching grid may stay on the CPU. Custom physical callbacks and the reviewed Hermitian eigensolver use CPU execution.

For a matched comparison, change only the execution policy. Compare deterministic observables with justified tolerances and stochastic estimates with their sampling uncertainty. Report setup, stepping and observation costs separately in a performance study. Never infer a speedup from the selected mode.

## Which examples should I try on a GPU?

These are placement considerations for the supplied implementations. The [local checks](verification.md) measure numerical agreement and device dispatches.

| Project | What can run on the GPU or what limits it |
| --- | --- |
| 01 · Spring | The particle Euler callback runs on CPU. A single oscillator has little independent work. |
| 02 · Chain | The full `pulse` study stores 128 translated pulses and two packet components in separate columns. Check launch counts and the maximum translation error. |
| 03 · Heat | The midpoint and exact solvers use transforms on small grids. The explicit stencil runs on CPU. |
| 04 · Tunneling | Dense complex transforms and phase multiplications make a natural first comparison. Keep intermediate states resident between observations. |
| 05 · Wells | The Hermitian eigensolver stays on CPU. Complex state operations have separate placement decisions. |
| 06 · Brownian motion | The reviewed stochastic velocity callback runs on CPU even for large ensembles. |
| 07 · Kepler | A single orbit offers little parallelism. A batch of orbits would need device-eligible force and update operations. |
| 08 · Ising | The ordered CPU update preserves the sampling rule. Parallel spin proposals require separate scientific validation. |
| 09 · Capacitor | The matrix-free stencil and conjugate-gradient loop run on CPU. |
| 10 · Fluid | Periodic pair search, forces and Verlet integration run on CPU. |
