# Checking the results

[Project guide](README.md) · [Sample results](../results/README.md) · [Execution and CUDA setup](execution.md) · [Crate versions](suite.md)

## Reproduce one comparison

Run these commands from the repository root. Substitute the two printed report directories for the example paths on the last line.

```sh
./physics run quantum-tunneling --study free-spectrum
./physics run quantum-tunneling --study free-spectrum --require-gpu
python3 tools/compare.py runs/results/CPU_RUN_ID runs/results/GPU_RUN_ID --require-dispatch
```

The [comparison tool](../tools/compare.py) needs Python 3.10 or later and its standard library. The launcher and the scientific analyses use Rust. Omit `--study free-spectrum` in both runs to compare whole campaigns. Use `--require-dispatch` to reject a pair with no confirmed GPU steps. The [execution guide](execution.md) explains how to identify the selected provider in a report.

## Run all ten cases

Use separate empty output roots for each profile and build. The loop runs every campaign, including both questions about the fluid. Allow several gigabytes for archives. Configure CUDA first and apply any machine-specific resource limits to the process running the loop.

```bash
set -e
models=(harmonic-oscillator kepler heat-equation quantum-wells capacitor
        coupled-chain quantum-tunneling brownian-motion ising lennard-jones)
for profile in quick full; do
    flags=()
    if [[ $profile == quick ]]; then flags+=(--quick); fi
    cpu="runs/$profile-cpu"
    gpu="runs/$profile-gpu"
    for model in "${models[@]}"; do
        PHYSICS_OUTPUT="$cpu" ./physics run "$model" "${flags[@]}"
    done
    for model in "${models[@]}"; do
        case "$model" in
            coupled-chain|quantum-tunneling) device=--require-gpu ;;
            *) device=--require-device ;;
        esac
        PHYSICS_OUTPUT="$gpu" ./physics run "$model" "${flags[@]}" "$device"
    done
    python3 tools/verify_campaigns.py "$profile" "$cpu/results" "$gpu/results" >"runs/$profile.json"
done
```

The [campaign checker](../tools/verify_campaigns.py) pairs reports by model, objective and profile. It checks the 44 study identities, three separate Brownian crossover products and expected task counts. For each chain and packet trajectory, the provider must match the model and the confirmed device step count must equal the requested step count. A successful device probe alone cannot pass that check.

Both checkers compare controls and seeds exactly, then compare estimates, fits, metrics and sampled curves with absolute tolerance 1e−10 or relative tolerance 1e−9. They also check the report links, execution summaries and SVG syntax. The checker reconciles each execution total with the per-plan record of valid bindings. For the oscillator, staged-compute validates each checkpoint on import and derives a comparison key that excludes the provider name. The checker verifies the SHA-256 digest of the opaque checkpoint bytes and requires exact equality of the two state keys. These tolerances describe numerical reproducibility for fixed inputs. They do not bound estimation, sampling or discretization error.

For maintainers, `python3 tools/refresh_samples.py runs/full-cpu/results runs/quick-cpu/results` replaces the selected [sample data](../results/README.md) and the compact figures in the model guides. Review the accompanying interpretations and archive the paired comparison JSON files when updating published examples.

Run the regression tests for the comparison tools with `python3 -m unittest discover -s tools`. The [Rust checks](suite.md#updating-the-suite) also validate all plans in both profiles without starting a scientific run.

## Workflow 0.21 measurements

The reference runs used Linux, Rust 1.101.0 and the [locked crates.io releases](suite.md). The CPU set contained nine logical CPUs. The CPU and mixed campaign batches shared a 14 GiB memory ceiling. The CUDA runs used an NVIDIA GeForce RTX 4090 with the MPS active thread percentage set to 60. This controls the execution resources available to clients. These checks measure numerical agreement, with no speedup or utilization claim.

| Paired profile | Numerical tasks per build | Chain GPU steps | Packet GPU steps | Largest absolute CPU to mixed difference |
| --- | ---: | ---: | ---: | ---: |
| [Quick](../results/reference/workflow-021-quick.json) | 543 | 13,824 | 16,028 | 1.53 × 10⁻¹³ or less |
| [Full](../results/reference/workflow-021-full.json) | 876 | 52,224 | 67,056 | 2.91 × 10⁻¹³ or less |

Each build produced 11 campaign reports with 46 sets of tables, figures and summaries per profile. The two extra sets come from the three independent crossover replicates. Only the chain and wave packet used CUDA for numerical work. The eight other models ran their numerical operations on CPU with CUDA initialized in the mixed build. The periodic chain results matched exactly. The packet differences are consistent with different floating-point Fourier implementations.

A separate launcher test ran the full chain with `--gpu` and the full packet with `--require-gpu` using the automatically detected local libraries. Both reproduced the step counts and numerical comparisons above. With local CUDA library discovery disabled and no system NVRTC, the quick chain pulse still initialized the RTX 4090, recorded `NoGpuProvider` in its plan diagnostics and completed on CPU with zero GPU steps under `--gpu`. With the same missing provider, `--require-gpu` rejected the run without publishing a result.

## Comparison with the preceding implementation

Across both profiles and both builds, the campaigns completed 2,838 numerical tasks. We compared the exports with the previous [quick](../results/reference/schema3-quick.json) and [full](../results/reference/schema3-full.json) runs, pairing each model, objective, profile and build. All 368 CSV tables and 184 SVG figures were byte-identical. All 184 study summaries and 44 answer files agreed after excluding execution metadata and the new checkpoint digest and comparison key. The original checkpoint bytes were included in that comparison.

The [sample results](../results/README.md) now reference the new CPU run IDs. The measured values, fitted parameters and plotted points are unchanged. This comparison checks that moving numerical operations into the suite preserved known results. The independent physical checks below address the models themselves.

## Toolchain and archive checks

The physics workspace uses Rust 1.101.0. An independent consumer used Rust 1.97.0 and a new crates.io lockfile to check the four upstream releases together. Its 17 integration tests passed with CUDA enabled. Native and staged-only builds also compiled, and the native dependency tree excluded the staged crates.

A full export of the compact chain campaign through Workflow’s `export` command reproduced the launcher’s 12 processed files byte for byte. Re-exporting the phase study with `./physics export` reproduced its figures, data, report page and answers. Both commands reject an existing destination.

## Independent checks

- **Restart and reuse.** Both oscillator methods reproduced 200 steps exactly after a restart at step 200. In separate quick runs, Workflow reused all three tasks of the phase study, both tasks of the uniform capacitor and both tasks of the pulse study. Each repeated study produced byte-identical `answers.json`.
- **Chain and heat.** The full pulse batch preserved translation symmetry at all sampled times across 128 origins. The alternating heat pattern had multipliers −0.8 and −1.2 on opposite sides of the explicit stability threshold.
- **Ising.** The [scaling study](../results/advanced/08-ising/README.md) reproduced the previous estimates, including a critical temperature of 2.251 ± 0.015 and a magnetization exponent of 0.100 ± 0.014. The uncertainty describes the jackknife across the sampled runs. Finite lattice sizes and the temperature window still limit the inference.
- **Fluid.** The new periodic neighbor traversal and force implementation changed individual long trajectories and some estimates relative to the historical run. The [tests](../cases/advanced/10-lennard-jones/model.rs) check periodic images, equal and opposite forces, the energy derivative, cutoff and virial. The [new diffusion estimates](../results/advanced/10-lennard-jones/README.md) agree between displacement and velocity methods within the observed seed variation. Two sizes and three seeds per size leave the bulk extrapolation open.

The [historical comparisons](verification-legacy.md) use older crates, study inputs and launch counters. A confirmed physical step can involve multiple GPU operations, so the two counters cannot be compared directly.
