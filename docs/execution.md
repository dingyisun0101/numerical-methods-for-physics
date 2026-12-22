# CPU and GPU execution

[Project guide](README.md) · [Study layout](workflow-and-campaigns.md) · [Capability map](suite.md)

**Planned interface.** There is no executable in this documentation release. The design gives each project the same controls while preserving its equations, grid, time step, precision, seeds and observation schedule.

```text
./physics run quantum-tunneling
./physics run quantum-tunneling --gpu
./physics run quantum-tunneling --require-gpu
./physics devices
```

| Choice | Intended behavior |
| --- | --- |
| Default | CPU execution. No CUDA initialization is required. |
| `--gpu` | Request automatic mixed CPU/CUDA placement. Explain any fallback when no accelerator is available. |
| `--require-gpu` | Require successful initialization of an eligible GPU. Individual operations may still run on the CPU. |
| `devices` | Show build support and detected device identities and capabilities. Detection alone gives no evidence of numerical work. |

The launcher should select a cached CUDA-enabled build on the first GPU request, building it if needed. A build failure should be visible to the user. A CPU-only installation should remain usable on its own. The current optional accelerator backend is NVIDIA CUDA.

## How the request reaches a study

The launcher's job is to select the runtime settings and hand the study or campaign to Workflow. Keep authored inputs unchanged. The effective study configuration must be captured before execution. At campaign launch resolve the choice for each eligible member. The campaign's own runtime file has no compute setting.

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

GPU-capable simulations must use Workflow's `BackendManaged` registration. This requires the full process-visible CPU budget, including in CPU mode for that registration. `BackendManagedNativeCpu` permits a bounded native CPU allocation and receives no GPU token. A runtime flag cannot turn that registration into a device-capable one. For a CPU-only case the launcher should explain the limitation and reject a strict GPU request. See the [backend contract](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/docs/backend-execution.md), [budget checks](https://github.com/dingyisun0101/Scientific-Workflow/blob/d2a09d4206cea14da85a64ced158bc46d537a0a0/rust/src/study/compilation.rs) and [working staged adapter](https://github.com/dingyisun0101/staged-compute/blob/90f6bb99d2b7d3a433ca5fc582f73a9fc490deba/tests/consumer/src/workflow/unit.rs).

## What to show after execution

Record the requested mode, build features, device identity or fallback diagnostic, precision, task size, CPU capacity and scientific outcome. Compare [execution reports](https://github.com/dingyisun0101/staged-compute/blob/90f6bb99d2b7d3a433ca5fc582f73a9fc490deba/src/execution/configuration.rs) before and after the numerical workload. Show changes in GPU launch callbacks, uploads, downloads, transferred bytes and synchronization time separately from device setup or verification.

- **GPU initialized, zero numerical dispatches** means the numerical work stayed on the CPU. Say this explicitly.
- **Positive dispatch count** establishes some accelerator work. The count alone says nothing about speedup or the fraction of work offloaded.
- **Failure after placement** must remain visible. A silent retry could hide a numerical or resource error.

The [placement guide](https://github.com/dingyisun0101/staged-math/blob/bee204c9946d732e0f8b1ce9cdf5b8a8020ad08a/docs/GPU.md) explains the costs of setup, data movement and repeated operations. The dense chain, heat solves and wave-packet transforms are good candidates for comparison. A small teaching grid may stay on the CPU. Custom physical callbacks and the reviewed Hermitian eigensolver use CPU execution.

For a matched comparison, change only the execution policy. Compare deterministic observables with justified tolerances and stochastic estimates with their sampling uncertainty. Report setup, stepping and observation costs separately in a performance study. Never infer a speedup from the selected mode.

## Which examples should I try on a GPU?

These are candidates based on the reviewed operations. The projects have no measured performance results yet.

| Project | What can run on the GPU or what limits it |
| --- | --- |
| 01 · Spring | The particle Euler callback runs on CPU. A single oscillator has little independent work. |
| 02 · Chain | Dense spring matrix products and updates are eligible. Multiple initial conditions can be stored in separate columns. |
| 03 · Heat | Dense positive-definite Cholesky solves and Fourier propagation have CUDA paths. Other factorization methods may stay on CPU. |
| 04 · Tunneling | Dense complex transforms and phase multiplications make a natural first comparison. Keep intermediate states resident between observations. |
| 05 · Wells | The Hermitian eigensolver stays on CPU. Complex state operations have separate placement decisions. |
| 06 · Brownian motion | The reviewed stochastic velocity callback runs on CPU even for large ensembles. |
| 07 · Kepler | A single orbit offers little parallelism. A batch of orbits would need device-eligible force and update operations. |
| 08 · Ising | The proposed ordered CPU update preserves the sampling rule. Parallel spin proposals require separate scientific validation. |
| 09 · Capacitor | Sparse matrix actions have a CUDA path. The proposed iterative solver still needs implementation and verification. |
| 10 · Fluid | Periodic search and pair forces need new implementations. Their eventual device coverage is open. |
