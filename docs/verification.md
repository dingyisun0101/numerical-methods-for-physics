# Checking the results

[Project guide](README.md) · [Sample results](../results/README.md) · [Execution and CUDA setup](execution.md) · [Crate versions](suite.md)

## Reproduce one comparison

Run these commands from the repository root. Substitute the two printed report directories for the example paths on the last line.

```sh
./physics run quantum-tunneling --study free-spectrum --cpu
./physics run quantum-tunneling --study free-spectrum --require-mixed
python3 tools/compare.py runs/results/CPU_RUN_ID runs/results/GPU_RUN_ID --require-dispatch
```

The [comparison tool](../tools/compare.py) needs Python 3.10 or later and its standard library. The launcher and the scientific analyses use Rust. Omit `--study free-spectrum` in both runs to compare whole campaigns. Use `--require-dispatch` to reject a pair with no confirmed GPU stages. The [execution guide](execution.md) explains how to identify the selected provider in a report.

## Run all ten cases

Use separate empty output roots for each profile and build. The loop runs every campaign at both precisions, including both questions about the fluid. It also requires actual GPU dispatch for the alternating heat mode. Allow several gigabytes for archives. Configure CUDA first and apply any machine-specific resource limits to the process running the loop.

```bash
set -e
models=(harmonic-oscillator kepler heat-equation quantum-wells capacitor
        coupled-chain quantum-tunneling brownian-motion ising lennard-jones)
for width in f32 f64; do
    for profile in quick full; do
        flags=(--precision "$width")
        if [[ $profile == quick ]]; then flags+=(--quick); fi
        cpu="runs/$profile-$width-cpu"
        gpu="runs/$profile-$width-gpu"
        for model in "${models[@]}"; do
            PHYSICS_OUTPUT="$cpu" ./physics run "$model" "${flags[@]}" --cpu
        done
        for model in "${models[@]}"; do
            PHYSICS_OUTPUT="$gpu" ./physics run "$model" "${flags[@]}" --require-mixed
        done
        python3 tools/verify_campaigns.py "$profile" "$cpu/results" "$gpu/results" >"runs/$profile-$width.json"
    done
    PHYSICS_OUTPUT="runs/strict-$width" ./physics run heat-equation \
        --study alternating --precision "$width" --require-mixed
done
```

The [campaign checker](../tools/verify_campaigns.py) pairs reports by model, objective and profile. It checks the 44 study identities, three separate Brownian crossover products and expected task counts. It verifies host execution and the exact [model-specific dispatch counts](execution.md#check-for-numerical-gpu-work) for all ten models. A successful device probe alone cannot pass that check.

Both checkers require matching study and trajectory precision and compare controls and seeds exactly. They compare estimates, fits, metrics and sampled curves with absolute tolerance 1e−10 or relative tolerance 1e−9. For the single-precision wave packet, the two FFT implementations accumulate rounding differences. The comparison uses an absolute or relative tolerance of $\min(0.002, 4N\,2^{-23})$ for that case alone, where $N$ is the longest trajectory in the study. This empirical allowance counts two transforms per step on each of the two backends. An initial allowance counting only one backend missed the full attenuation fit intercept and some resonance measurements. The saved comparison includes both the limit and the observed maximum absolute difference. Use the double-precision runs when small transmission differences matter. They also check the report links, execution summaries and SVG syntax. The checker reconciles each execution total with Wishbone operation counters. The oscillator checks its checkpoint revision, parameters, width and state on import. In the convergence study, the first 400 or 800 transitions can select a common end time from 1,600 recorded iterations. The dispatch check covers all recorded iterations and any checkpoint replay. Its comparison key contains the original portable state bytes. The checker verifies the SHA-256 digest of the opaque checkpoint bytes and requires exact equality of the two state keys. These tolerances describe numerical reproducibility for fixed inputs. They do not bound estimation, sampling or discretization error.

For maintainers, `python3 tools/refresh_samples.py runs/full-f64-cpu/results runs/quick-f64-cpu/results` replaces the selected [sample data](../results/README.md) and the compact figures in the model guides. Review the accompanying interpretations and archive the paired comparison JSON files when updating published examples.

Run the regression tests for the comparison tools with `python3 -m unittest discover -s tools`. The [Rust checks](suite.md#updating-the-suite) also validate all plans in both profiles without starting a scientific run.

## Release checks

The release candidate used Workflow 0.24.0 and Wishbone revision
`21236bb`. One compact study from each of the ten models ran with
`--require-mixed` on an RTX 4090. The comparison tools verified the
expected named GPU operations and positive CPU work for all 49 trajectories.
All 44 studies passed linked preflight in both profiles. The checks cover
device placement and counts. They do not update the earlier timings.

After publication, the locked runner repeated the coupled-chain pulse
study with `--require-mixed`. Its trajectory recorded 20 host operations
and 768 calls each to the GPU stencil, addition and linear combination.
The online release check verified all five registry checksums.

## Earlier API checks at 38f2a94

The [plan comparison](../runner/tests/plans.rs) matched preview and linked
preflight across 11 campaigns and 44 studies in both profiles. Including
replicates, the full profile scheduled 876 numerical invocations and the
quick profile scheduled 543. The comparison covered member order, precision,
program counts and numerical counts. It created no experiment output.
The [execution report test](../runner/src/backend.rs) verifies the flat
receipt format with synthetic operation counts and rejects a different
kernel or a missing update. The 15 comparison tests include a GPU-only
receipt accepted for explicit `--require-gpu` and rejected for the default
mixed campaign. These checks do not execute CUDA workloads.

```sh
cargo test --offline --locked -p physics-runner --test plans
cargo test --offline --locked -p physics-runner --bin physics-runner
```

The workspace and its test targets compiled offline for CPU and CUDA with [Wishbone `38f2a94`](suite.md#using-the-current-wishbone-api). The focused CPU checks passed in both precisions. Six chain checks covered kick order, separate rounding of the drift and independent spectra for an impulse and an alternating sequence. Two fluid checks covered periodic pairs, force, energy and virial. Earlier Python checks covered rejection of incomplete chain operations and the old split drift on current mixed receipts.

```sh
cargo check --workspace --offline --locked --tests
cargo check --workspace --offline --locked --tests --all-features
cargo test --offline --locked -p physics-models --lib coupled_chain::simulation:: -- --test-threads=1
cargo test --offline --locked -p physics-models --lib periodic_force_energy_and_virial_share_the_shifted_law
python3 -m unittest discover -s tools
```

The [mixed chain contract](execution.md#check-for-numerical-gpu-work) now requires one stencil, one velocity addition and one ordered drift for every step. The 3,072-step pulse therefore requires 9,216 GPU dispatches. The earlier 12,288 count came from a separate multiplication and addition in the drift. The new count is a requirement. CUDA execution, campaign comparisons and timings remain unverified for this revision. All measurements below describe earlier revisions.

## Wishbone catalog update at 4695c8d

The [archived measurement](../results/reference/wishbone-4695c8d.json) repeats the [first migration experiment](../results/reference/wishbone-migration.json) after the update to `4695c8d`. Both rounds compare the original `ccf7aab` against the corresponding Wishbone build on the same machine. Workflow is a local 0.23 checkout based on `71ee798` with its managed runtime adapter. The new round uses Wishbone `4695c8d`. The earlier one used `70447c3`. The rebuilt original reference tests, oscillator tests and CUDA runner have the same SHA-256 digests as in the first round.

Each time is a median in milliseconds for four alternating pairs after warming both executables. Each ratio divides the Wishbone time by the original time in that round. The builds use release optimization, logical CPUs 12–15, binary64 and an RTX 4090. Device dispatch counts matched across the two Wishbone builds. Host load varies, so the paired ratios give a better comparison than a difference between rounds. The measurements include Workflow capture, execution and report export. They cannot isolate changes to a single kernel.

| Study | Earlier original | Earlier Wishbone | Earlier ratio | New original | New Wishbone | New ratio | GPU dispatches |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Oscillator phase | 893 | 1,424 | 1.60× | 803 | 1,041 | 1.30× | 1,200 |
| Chain pulse, full | 1,252 | 3,234 | 2.58× | 978 | 1,498 | 1.53× | 12,288 |
| Alternating heat | 1,141 | 1,134 | 0.99× | 1,031 | 997 | 0.97× | 40 |
| Packet spectrum | 2,094 | 2,135 | 1.02× | 1,941 | 1,945 | 1.00× | 640 |
| Well transfer | 785 | 1,158 | 1.47× | 671 | 1,048 | 1.56× | 1,551 |
| Brownian crossover | 1,781 | 2,087 | 1.17× | 1,526 | 1,681 | 1.10× | 1,200 |
| Kepler ellipse | 886 | 1,118 | 1.26× | 670 | 995 | 1.49× | 10 |
| Ising enumeration | 1,294 | 1,135 | 0.88× | 1,109 | 1,085 | 0.98× | 768 |
| Uniform capacitor | 691 | 1,087 | 1.57× | 665 | 1,014 | 1.52× | 224 |
| Fluid conservation | 1,414 | 1,734 | 1.23× | 1,396 | 1,709 | 1.22× | 5,000 |

The full chain pulse used 128 origins and 3,072 steps. The new summary and both numerical tables again matched the original exactly after normalizing provider details. The other studies used quick settings. The original implementation could require GPU computation only for the chain, wave packet and forward heat solver. The new implementation checked both host work and each required numerical GPU stage on all ten.

The independent CPU comparison used eight alternating pairs. The 18 model reference tests took 527.8 ms on the original and 597.4 ms on the updated checkout. The seven oscillator tests took 0.93 ms and 1.75 ms. The chain regression took 3.26 ms and 14.93 ms. Use the [benchmark procedure below](#mixed-execution-and-migration-timing) to reproduce the measurements.

The [additional checks](../results/reference/wishbone-4695c8d-checks.json) ran quick CPU and default mixed versions of the chain pulse, heat cooling, Brownian crossover and free packet spectrum at both precisions. The three Brownian replicates remain separate, giving 12 paired products and 16 trajectory pairs in all. The cooling study exercised forward Euler, midpoint and exact propagation. The chain yielded identical spectra and summaries with one and four CPU threads. The only CPU to mixed differences came from the wave packet, with maxima 1.99 × 10⁻⁵ at f32 and 1.76 × 10⁻¹⁴ at f64. Both passed the same tolerances as the first migration. The [quick campaign comparisons](#quick-campaign-verification-with-required-mixed-execution) include both rounds.

To reproduce the additional checks, use the [single-study procedure](#reproduce-one-comparison) with `--quick` and each `--precision` value. Select `coupled-chain --study pulse`, `heat-equation --study cooling`, `brownian-motion --study crossover` or `quantum-tunneling --study free-spectrum`. Repeat the CPU pulse with `taskset --cpu-list 12` and `taskset --cpu-list 12-15` to compare the effect of worker capacity. The two runs should agree on the numerical tables after the change in allocation.

## Quick campaign verification with required mixed execution

The CPU and CUDA workspace builds each passed 56 Rust tests. Thirteen Python checks passed, including rejection of missing host work and partial GPU work.

### Catalog revision `4695c8d`

All 11 quick campaigns passed at both precisions for the CPU reference and the default mixed policy. Each of the four combinations covered 44 studies, 46 products and 543 trajectories. The comparisons matched all 1,086 pairs across 2,172 trajectories. Every mixed trajectory completed its required GPU operations and recorded positive host work with no fallback.

| Width | CPU host operations | GPU dispatches in CPU runs | Mixed host operations | Mixed GPU dispatches | Largest absolute difference |
| --- | ---: | ---: | ---: | ---: | ---: |
| [f32](../results/reference/wishbone-4695c8d-quick-f32.json) | 7,033,266 | 0 | 6,942,574 | 421,640 | 2.51 × 10⁻⁴ |
| [f64](../results/reference/wishbone-4695c8d-quick-f64.json) | 7,025,892 | 0 | 6,937,900 | 418,940 | 1.52 × 10⁻¹³ |

Only the wave packet differed between policies. Its largest absolute differences came from the refinement study at both precisions and stayed within the existing tolerances. Compared with the first migration, every product retained its GPU dispatch count and maximum absolute difference. The [spectral heat update](../cases/basic/03-heat-equation/algorithm.rs) recorded 2,880 fewer mixed host operations at each precision, two per spectral step across cooling, grid, relaxation and spreading. Operation counts measure coverage. Their costs vary by operation and input size.

The quick checks used one CUDA-capable runner built by `cargo test --workspace --locked --all-features`. The development profile optimizes the numerical models and Wishbone. The executable had SHA-256 `7ba0b03da1ee9b608be3cdd28fed299160a1e5776b10e062be60ebe9365b4939`. Each CPU reference used `--cpu` on logical CPUs 12–15. Default mixed runs used logical CPUs 16–19 and an RTX 4090. Runs overlapped for correctness checks. Use the separate release runs above for timing.

To reproduce these archived counts, use the migration code and checker for `4695c8d`, run only the `quick` profile in the [campaign loop](#run-all-ten-cases) and omit the separate `runs/strict-$width` command. To reuse a single binary for both policies, replace `./physics` with `target/debug/physics-runner` after the all-feature build. For mixed runs supply [the CUDA libraries](execution.md#check-for-numerical-gpu-work) through `WORKFLOW_RUNTIME_LIBRARIES`. The default policy and `--require-gpu` both reject a trajectory missing any required GPU operation. The checker reports reference counts under `cpu_host_operations` and `cpu_gpu_dispatches` and mixed counts under `host_operations` and `gpu_dispatches`.

### First migration at `70447c3`

All 11 campaigns across ten models completed in each precision and policy on a GeForce RTX 4090 and a Core i9-13900KF. Each run covered 44 studies, 46 products and 543 trajectories. The four combinations completed 2,172 trajectories. We used optimized CUDA-capable runners with `--cpu` for the reference and the default policy for mixed execution. The checks used four logical CPUs per process. The double-precision runs included reruns of the oscillator and Ising campaigns after the two fixes described below.

| Paired exports | Mixed GPU dispatches | Mixed host operations | Largest CPU to mixed absolute difference |
| --- | ---: | ---: | ---: |
| [f32](../results/reference/wishbone-quick-f32.json) | 421,640 | 6,945,454 | 2.51 × 10⁻⁴ |
| [f64](../results/reference/wishbone-quick-f64.json) | 418,940 | 6,940,780 | 1.52 × 10⁻¹³ |

All reported measurements, fits and tables matched exactly outside the wave packet. The packet results met the existing tolerances above. Every mixed trajectory had the expected numerical GPU operations, positive host work and no fallback. The CPU runs reported no GPU dispatches. The full study sizes passed plan checks. Only the full chain pulse ran in the migration timing experiment.

### Comparison with the pre-migration CPU implementation

A [separate check](../tools/compare_migration.py) compared the quick f64 CPU summaries and reported estimates against revision `ccf7aab`. The [comparison record](../results/reference/wishbone-cpu-migration.json) covers all 543 trajectory pairs. The checker matches controls, seeds, design, fits and estimates, translating the heat excitation tags and comparing the oscillator checkpoint’s iteration and two coordinates across serialization formats. The migration changes the checkpoint format. Keep the original executable to resume older archives.

Of 8,371 metric entries, 6,734 matched exactly. The scientific outputs passed the standard absolute or relative tolerance. The checker records conjugate-gradient iteration counts and final residuals separately because Wishbone rescales the search direction during the solve. All 20 solves met their targets. In the 32-interval harmonic capacitor grid the older solver stopped after 43 iterations with residual 4.11 × 10⁻¹¹. Wishbone stopped after 42 with residual 3.98 × 10⁻¹⁰ against the same 4 × 10⁻¹⁰ limit. This difference between implementations does not change the CPU to mixed test, which checks the iteration counts and residual history at each width.

To reproduce this check, run the quick f64 CPU loop above once in each checkout with different output roots. Omit `--cpu` for the earlier revision, whose default is CPU. Then pass the two results directories to `python3 tools/compare_migration.py BEFORE/results AFTER/results`.

## Mixed execution and migration timing

The [paired measurements](../results/reference/wishbone-migration.json) compare the pre-migration revision `ccf7aab` with the private migration checkout, local Wishbone `70447c3` and Workflow 0.23 based on `71ee798`. The recording includes executable hashes, individual wall times and dispatch counts. The machine had an Intel Core i9-13900KF and an NVIDIA GeForce RTX 4090. Linux restricted each command to logical CPUs 12–15. Both builds used Rust 1.101.0, release optimization and their locked dependencies.

Each row is the median of four end-to-end runs per build after one warm-up each. Pairs alternate which executable runs first. The same binary64 study settings, controls and seeds apply to both builds. The pulse study used the full grid. Other rows selected the quick profile. Times cover startup, runtime library capture, execution, analysis and report export. Compilation and post-run comparisons are outside the timing window.

| Study | Baseline ms | Wishbone ms | Time ratio | Wishbone GPU dispatches |
| --- | ---: | ---: | ---: | ---: |
| Oscillator phase | 893 | 1,424 | 1.60× | 1,200 |
| Chain pulse, full | 1,252 | 3,234 | 2.58× | 12,288 |
| Alternating heat | 1,141 | 1,134 | 0.99× | 40 |
| Packet spectrum | 2,094 | 2,135 | 1.02× | 640 |
| Well transfer | 785 | 1,158 | 1.47× | 1,551 |
| Brownian crossover | 1,781 | 2,087 | 1.17× | 1,200 |
| Kepler ellipse | 886 | 1,118 | 1.26× | 10 |
| Ising enumeration | 1,294 | 1,135 | 0.88× | 768 |
| Uniform capacitor | 691 | 1,087 | 1.57× | 224 |
| Fluid conservation | 1,414 | 1,734 | 1.23× | 5,000 |

The chain, forward heat and wave packet required CUDA in both builds. For the other seven the baseline could only require device initialization. All ten migrated studies require recorded CPU operations and complete GPU stages. This measures the change in the cost of running the scientific question, including new device work. One Brownian pair took 27.4 s and 12.6 s during a shared-host slowdown. The recording retains both samples. Four pairs on a shared machine support an order-of-magnitude comparison and cannot isolate small differences.

Two verification fixes followed timing. The oscillator now reports the full number of recorded iterations separately from the analysis window. An optional fit without two distinct predictor values and a correlation estimate for a saturated lattice now report an unresolved result without issuing a failing operation. Neither case was part of the timed mixed studies.

The full chain pulse check compared 3,072 steps and 128 pulse origins. The summary and both CSVs had zero numerical difference after removing provider details and comparing the device ordinal. Missing hardware also failed as expected. With `CUDA_VISIBLE_DEVICES` empty, the default oscillator phase study failed before export.

The independent CPU checks use eight alternating pairs after one warm-up, a fresh process for each timing and a single test thread. The same 18 model reference tests took 537 ms and 625 ms. The seven oscillator checks took 0.95 ms and 1.34 ms, where process startup contributes substantially. The fine-grid well check used 511 interior points and 16,000 midpoint steps at binary32. It took 142 ms and 180 ms and retained the parity, residual, norm and period checks. The short CPU chain regression took 3.51 ms and 14.99 ms. These CPU tests exclude project capture and export.

To reproduce, configure [CUDA libraries](execution.md#check-for-numerical-gpu-work) and cache the locked Cargo packages for both checkouts. Use a new scratch directory on a filesystem with space for the optimized binaries and captured libraries. The script uses the legacy runner’s preload mechanism and the migrated runner’s explicit runtime library capture for the same files.

```bash
work=$(mktemp -d)
mkdir "$work/baseline"
git archive ccf7aab -- Cargo.toml Cargo.lock rust-toolchain.toml cases runner |
    tar -xf - -C "$work/baseline"
taskset --cpu-list 12-15 python3 tools/measure_migration.py "$work" >"$work/paired.json"
```

## Initial migration checks before requiring mixed execution

The first local Wishbone 0.0.6, Wishbone Physics 0.0.5 and Workflow 0.23 implementation ran all eleven quick CPU campaigns at double precision. The 44 studies produced 46 reports and 543 trajectories. Four CPU cores were available to each selected run. The [comparison tool](../tools/compare.py) verified the report links and study designs.

Three standalone studies also ran at both precisions with `--require-gpu` on an RTX 4090. Matched CPU runs used the same inputs and seeds. The reported differences are maximum absolute differences across the compared outputs.

| Quick study | Confirmed GPU steps per width | Largest difference at f32 | Largest difference at f64 |
| --- | ---: | ---: | ---: |
| Heat, alternating mode | 40 across two trajectories | 0 | 0 |
| Chain, translated pulses | 768 | 0 | 0 |
| Wave packet, free spectrum | 128 | 1.99 × 10⁻⁵ | 1.76 × 10⁻¹⁴ |

The oscillator phase study also ran with `--require-device`. It reported zero GPU steps and verified 200 replayed steps per method. The full study sizes passed plan checks. The quick measurements do not establish full-size performance or cross-device equivalence for other studies.

## Historical measurements

The sections below describe archived results from earlier implementations. The published timings and archived comparisons predate the Wishbone migration. Use the current commands above for a new measurement.

### Scientific values and study design

The [comparison record](../results/reference/scientific-values.json) uses the last published physics implementation at [af96c2b](https://github.com/dingyisun0101/numerical-methods-for-physics/tree/af96c2b) as the baseline. The records use `c` for CPU and `g` for the CUDA-enabled build. Every configuration covers 11 complete scientific questions across ten models. Three independently seeded Brownian crossover results bring the 44 studies to 46 products. Each product includes a numerical answer, its measurement tables, a plot and the design supplied by Workflow.

| Profile | Trajectories per precision and build | Comparison records |
| --- | ---: | --- |
| Quick | 543 | [f32](../results/reference/workflow-023-quick-f32.json) · [f64](../results/reference/workflow-023-quick-f64.json) |
| Full | 876 | [f32](../results/reference/workflow-023-full-f32.json) · [f64](../results/reference/workflow-023-full-f64.json) |

Each [study](workflow-and-campaigns.md) declares the experimental role of its inputs, units and estimation method. The [plan tests](../runner/tests/plans.rs) check variable coverage against both sets of parameters. The [numerical tests](../cases/tests/reference.rs) include constant predictor support, an eccentricity that rounds to one at single precision, and a saturated magnet with no measurable correlation time. The [report checker](../tools/compare.py) verifies that estimates, integer counts, flags and unresolved measurements agree with the exported study.

Each comparison with the baseline matched 8,296 quick and 13,074 full scalar measurements exactly, at each precision and in each build. It checked the old numeric flags against their new Boolean values separately. It excluded the new replica and orbital-axis labels, the old zero-valued reference error for strips and four single-mode diagnostics that had no meaning for a spreading pulse. The comparison covers observables. File layouts and the set of reported fits changed.

The CPU and CUDA builds each passed 51 Rust tests. Seven Python checks passed. A copy containing only the tracked source also passed offline Cargo checks of all targets with the default and full feature sets. The paired experiments used nine logical CPUs, a 14 GiB limit and an NVIDIA GeForce RTX 4090 with a 60% MPS active-thread limit.

| Profile | Chain steps | Heat Euler steps | Wave packet steps | Largest packet difference at f32 | Largest packet difference at f64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Quick | 13,824 | 488 | 16,028 | 2.51 × 10⁻⁴ | 1.52 × 10⁻¹³ |
| Full | 52,224 | 3,152 | 67,056 | 6.66 × 10⁻⁴ | 2.91 × 10⁻¹³ |

Step counts are per precision. Across 44 pairs of campaign runs the check covered 5,676 trajectories and 305,544 numerical GPU steps. Two additional runs of the alternating mode with required GPU placement confirmed 80 steps each. All 368 sample CSV files and all 368 plots were identical to their baseline counterparts for the same profile, precision and build. The revised reports include headline estimates for every study, including the 16 products that previously had none.

The chain and heat calculations matched CPU values exactly. Wave packet differences stayed within the FFT comparison limits described above. The other seven models and two Fourier methods of the heat study computed on the CPU in both builds. Their device records establish successful initialization only.

The [sample tables](../results/README.md) retain the investigation and precision details. In particular, a fit can be unavailable even when every trajectory finishes. Only the heat study that changes the Fourier mode and the orbit study that changes the prescribed semimajor axis measure the corresponding scaling laws. Changing the grid or integrator alone cannot identify either exponent.

## Checking the ownership refactor

The archived run used the [previous suite and Workflow](suite.md#packages-and-responsibilities)
with Rust 1.101.0. Both builds passed 48 Rust tests each, including an independent
single-precision check on the first four box energies. Six Python tests passed.
A clean source checkout also passed offline checks for all targets with
default features and with all features.

All ten models completed 11 campaigns covering 44 study definitions.
The [comparison record](../results/reference/ownership.json) includes the
before-and-after counts, the largest numerical differences and separate
required-GPU heat runs. Each of those extra runs confirmed 80 steps.

| Profile | Trajectories per build and precision | CPU and mixed comparisons |
| --- | ---: | --- |
| Quick | 543 | [f32](../results/reference/workflow-0222-quick-f32.json) · [f64](../results/reference/workflow-0222-quick-f64.json) |
| Full | 876 | [f32](../results/reference/workflow-0222-full-f32.json) · [f64](../results/reference/workflow-0222-full-f64.json) |

The GPU checks used an NVIDIA GeForce RTX 4090 under a 60% MPS active-thread
limit. The host process group had nine logical CPUs and a 14 GiB memory
limit. Count confirmed numerical steps from the plans. A device record
alone only establishes initialization.

| Profile | Chain | Wave packet | Forward heat | Total GPU steps per precision |
| --- | ---: | ---: | ---: | ---: |
| Quick | 13,824 | 16,028 | 488 | 30,340 |
| Full | 52,224 | 67,056 | 3,152 | 122,432 |

Chain and heat matched CPU exactly at both widths. The largest absolute
wave-packet differences in the full runs were 6.66 × 10⁻⁴ at binary32
and 2.91 × 10⁻¹³ at binary64, within the existing FFT comparison tolerances.
The heat midpoint and exact methods run on CPU. The oscillator, wells,
Brownian motion, Kepler, Ising, capacitor and fluid cases also use CPU
numerics in mixed mode.

Compare the archived scientific products against the
[previous revision](https://github.com/dingyisun0101/numerical-methods-for-physics/tree/233d884ef9fc62f693570ffde31071aff478c764).
For each profile, precision and build, the comparison includes 92 CSVs, 46 SVGs and
57 JSON files. The HTML index includes run-specific navigation and is checked
for complete report links separately.

Both builds reproduced every binary64 CSV, SVG and JSON file. At binary32 the empty-box study
changed when inverse iteration began using the common tridiagonal solver.
Constructing the diagonal before eliminating the previous row changes where
rounding occurs. The largest relative error of the first four energies against
the exact discrete values was below 4.37 × 10⁻⁷ for the quick grid and 1.38 × 10⁻⁶
for the full grid. The fitted length exponent on the full grid changed from
−2.00000036 to −2.00000106. All changes were confined to the two box CSVs, its plot,
its summary and the final answer file for the wells campaign.

## Named state and deferred precision

The [algorithm](../cases/basic/01-harmonic-oscillator/src/algorithm.rs) computes one Euler update with named position and velocity. The [simulation](../cases/basic/01-harmonic-oscillator/src/simulation.rs) attaches its declared state to a particular precision. The oscillator tests exercise both integrators and both geometries, reject an input that disappears at single precision and verify checkpoint continuation. A restart at a different precision must fail.

Use two comparisons when revising a case. First compare the same profile, precision, provider and scientific objective before and after the change. Match reports by the model and objective in `answers.json`. Compare CSV tables, SVG plots, per-study JSON summaries and final answers. Then compare host and mixed execution for the new version with `verify_campaigns.py`. This second comparison checks plan counters, seed assignments and the allowed numerical differences between providers.

### Forward Euler heat diffusion

The [heat comparison](../results/reference/heat-site-rule.json) covers all five studies at both precisions. The [baseline](https://github.com/dingyisun0101/numerical-methods-for-physics/tree/5fbe635cd15e1a6ea69561b587d0bf70dd03dee8) used a manually indexed loop. The [new update](../cases/basic/03-heat-equation/algorithm.rs) reads the left, center and right temperatures. Every forward trajectory in the mixed runs used `cuda-site-stencil` on a GeForce RTX 4090 with the MPS active thread percentage set to 60. Midpoint and exact propagation stayed on the CPU.

| Profile | Trajectories per run | Forward trajectories | Confirmed GPU steps per width | Largest absolute CPU to mixed difference |
| --- | ---: | ---: | ---: | ---: |
| Quick | 31 | 9 | 488 | 0 |
| Full | 44 | 11 | 3,152 | 0 |

The eight reports reproduced all 80 baseline CSVs and 40 SVGs byte for byte. The 40 summaries and eight final answer files matched after excluding execution metadata. The forward Euler plan now records the actual temperature updates. The alternating check evolves the expected amplitude independently on the host. Its reference calculation contributes no managed steps. A separate pointwise field test covers stable and unstable modes at both widths.

The workspace passed 47 Rust tests in each build and six Python tests. Two additional `--study alternating --require-gpu` runs confirmed all 80 steps per width across the two ratios. A compact `--gpu` run confirmed 488 steps. To reproduce the full comparison, run the following commands from the project root and supply the printed report directories to the last command.

```sh
./physics run heat-equation --precision f64
./physics run heat-equation --precision f64 --require-device
python3 tools/compare.py runs/results/CPU_RUN_ID runs/results/MIXED_RUN_ID --require-dispatch
```

Repeat with `f32` and add `--quick` to both launcher commands for the smaller profile. The device step counts verify execution. The solver reads each step for diagnostics, and these checks do not measure a speed advantage.

### Coupled chain on the shared site stencil

The [site rule comparison](../results/reference/chain-site-rules.json) covers the complete wave-transport campaign on CPU and required CUDA at both precisions. The [baseline](https://github.com/dingyisun0101/numerical-methods-for-physics/tree/5fbe635cd15e1a6ea69561b587d0bf70dd03dee8) used a dedicated spring kernel. That earlier site equation used staged-math 0.6.2 and the workspace pinned staged-physics 0.4.2.

| Profile | Widths tested | Trajectories per run | Confirmed GPU steps per width | Largest absolute CPU to GPU difference |
| --- | --- | ---: | ---: | ---: |
| Quick | `f32` and `f64` | 8 | 13,824 | 0 |
| Full | `f32` and `f64` | 10 | 52,224 | 0 |

Each trajectory completed every requested device step on an RTX 4090 under an MPS active thread limit of 60%. Across eight reports, all 48 CSV tables, 24 SVG plots and eight `answers.json` files matched the baseline byte for byte. The 24 study summaries matched after changing only the old CUDA provider name to `cuda-site-stencil` in the comparison. All 128 origins in the full pulse study had zero sampled translation error. These checks cover the chain. The earlier suite-wide results below retain their original provider names.

The workspace passed 46 Rust tests in each build, including a direct test of the velocity-first update with unequal mass and stiffness at each precision. The five Python comparison tests also passed.

### Workflow 0.22 and deferred precision

The [readability refactor](https://github.com/dingyisun0101/numerical-methods-for-physics/tree/2d0f489ec498ecfd1933233e16e9b97e972008f5) uses Workflow 0.22.1. The earlier [Workflow 0.22.0 runs](https://github.com/dingyisun0101/numerical-methods-for-physics/tree/e3d7d6328db133260ba7748045fcfc722ba6ebce/results/reference) provide the baseline for each profile, precision and provider.

Across 88 campaign reports, all 736 CSV tables, 368 SVG plots, 368 study summaries and 88 final `answers.json` files matched the baseline byte for byte. This includes the oscillator checkpoint and comparison key. The comparison excludes run directories, timestamps and HTML navigation pages. It checks numerical reproducibility under the refactor. The [independent checks](#independent-checks) assess the physical and numerical methods.

These archived cases used [registry releases](suite.md#packages-and-responsibilities). To compare single precision, add `--precision f32` to both invocations in the loop. Keep a separate output root for each precision. The comparison requires explicit precision metadata, which older archived runs lack.

Each build produces 11 campaign reports and 46 products from 44 studies. The Brownian crossover contributes three replicates. The CPU and mixed jobs used logical CPUs 0–8. The CUDA tests ran on a GeForce RTX 4090 with the MPS active thread percentage set to 60. In these earlier runs, the chain and packet required confirmed GPU execution. The other eight cases ran their equations on CPU in both builds.

| Profile and simulation width | Tasks per build | Chain GPU steps | Packet GPU steps | Largest absolute CPU to mixed difference |
| --- | ---: | ---: | ---: | ---: |
| [Quick f64](../results/reference/workflow-0221-quick-f64.json) | 543 | 13,824 | 16,028 | 1.52 × 10⁻¹³ |
| [Quick f32](../results/reference/workflow-0221-quick-f32.json) | 543 | 13,824 | 16,028 | 2.51 × 10⁻⁴ |
| [Full f64](../results/reference/workflow-0221-full-f64.json) | 876 | 52,224 | 67,056 | 2.91 × 10⁻¹³ |
| [Full f32](../results/reference/workflow-0221-full-f32.json) | 876 | 52,224 | 67,056 | 6.66 × 10⁻⁴ |

The CPU and CUDA chain results matched exactly at both widths. The largest full single-precision difference occurred in the intercept of the wave packet's log transmission fit. These absolute differences span different quantities and units. Use the linked records to check the product of interest.

### What changes when the study precision changes?

The full CPU reports below use identical physical inputs and seed assignments within each pair. The temperature and exponent uncertainties are jackknife standard errors. Fit errors and finite-size bias still matter.

| Estimate | Single precision | Double precision |
| --- | ---: | ---: |
| [Well transfer period](cases/05-quantum-wells.md) | 67.16541 | 67.16534 |
| [Log transmission slope](cases/04-quantum-tunneling.md) | −1.81909 | −1.81922 |
| [Capacitance versus spacing exponent](cases/09-capacitor.md) | −0.8307241 | −0.8307239 |
| [Ising critical temperature](cases/08-ising.md) | 2.230 ± 0.025 | 2.251 ± 0.015 |
| Ising magnetization exponent β | 0.081 ± 0.018 | 0.100 ± 0.014 |

For Ising, the [indexed random generator](https://github.com/dingyisun0101/staged-math/blob/v0.6.2/src/random/indexed.rs) takes the highest 24 or 53 bits of a draw. The acceptance probability also uses the selected width. One different Metropolis decision can change the rest of a trajectory. Compare observables and uncertainties across widths. The table alone cannot isolate a systematic precision bias.

### Precision and reuse

A separate launcher check repeated the oscillator phase study at `f32` with `--reuse-from`. Workflow reused all three tasks and the exported sample CSV was byte-identical. With `--precision f64` and the same source run, it recomputed the tasks. The output trajectories changed. The checkpoint test also rejects restoration into a different representation. A `--quick --study pulse --precision f32 --require-gpu` chain run through `./physics` confirmed 768 CUDA steps and zero measured translation error.

### Interpretation

- The capacitor met its requested true residual in all 26 full and all 20 quick double-precision solves. At single precision every solve exceeded the requested residual. The largest scaled residual in the full single-precision sweep was $4.69\times10^{-7}$. See [the residual calculation](cases/09-capacitor.md) before using those estimates.
- The full single-precision wells used 35 solves. The largest norm error was $2.10\times10^{-4}$ and the maximum relative difference between measured and predicted transfer periods was $5.51\times10^{-5}$.
- Comparing the double-precision sample tables with the [prior revision](https://github.com/dingyisun0101/numerical-methods-for-physics/tree/215ba751e52016e0b2a7a52ea461b776cf326f86/results), four pre-existing columns changed in the capacitor and well samples. The largest absolute change was below $2.14\times10^{-12}$. New columns report the numerical checks.

## Workflow 0.21 measurements

The earlier reference runs used Linux, Rust 1.101.0 and Workflow 0.21.0. The CPU set contained nine logical CPUs. The CPU and mixed campaign batches shared a 14 GiB memory ceiling. The CUDA runs used an NVIDIA GeForce RTX 4090 with the MPS active thread percentage set to 60. This controls the execution resources available to clients. These checks measure numerical agreement, with no speedup or utilization claim.

| Paired profile | Numerical tasks per build | Chain GPU steps | Packet GPU steps | Largest absolute CPU to mixed difference |
| --- | ---: | ---: | ---: | ---: |
| [Quick](../results/reference/workflow-021-quick.json) | 543 | 13,824 | 16,028 | 1.53 × 10⁻¹³ or less |
| [Full](../results/reference/workflow-021-full.json) | 876 | 52,224 | 67,056 | 2.91 × 10⁻¹³ or less |

Each build produced 11 campaign reports with 46 sets of tables, figures and summaries per profile. The two extra sets come from the three independent crossover replicates. Only the chain and wave packet used CUDA for numerical work. The eight other models ran their numerical operations on CPU with CUDA initialized in the mixed build. The periodic chain results matched exactly. The packet differences are consistent with different floating-point Fourier implementations.

A separate launcher test ran the full chain with `--gpu` and the full packet with `--require-gpu` using the automatically detected local libraries. Both reproduced the step counts and numerical comparisons above. With local CUDA library discovery disabled and no system NVRTC, the quick chain pulse still initialized the RTX 4090, recorded `NoGpuProvider` in its plan diagnostics and completed on CPU with zero GPU steps under `--gpu`. With the same missing provider, `--require-gpu` rejected the run without publishing a result.

## Historical comparison of Workflow 0.21 with its predecessor

Across both profiles and both builds, the campaigns completed 2,838 numerical tasks. We compared the exports with the previous [quick](../results/reference/schema3-quick.json) and [full](../results/reference/schema3-full.json) runs, pairing each model, objective, profile and build. All 368 CSV tables and 184 SVG figures were byte-identical. All 184 study summaries and 44 answer files agreed after excluding execution metadata and the new checkpoint digest and comparison key. The original checkpoint bytes were included in that comparison.

For that migration, the measured values, fitted parameters and plotted points were unchanged. This comparison checks that moving numerical operations into the suite preserved known results. The independent physical checks below address the models themselves.

## Toolchain and archive checks

The physics workspace uses Rust 1.101.0. For Workflow 0.22.1, the CPU and CUDA builds each passed 44 Rust tests. A clean archive of the source commit passed the same tests with all features and validated the oscillator and chain plans. The one-command launcher also ran the single-precision phase study on CPU and the pulse study on CUDA. All 768 quick pulse steps ran on the device.

For the earlier Workflow 0.21 migration, an independent consumer used Rust 1.97.0 and a new crates.io lockfile to check the four upstream releases together. Its 17 integration tests passed with CUDA enabled. Native and staged-only builds also compiled, and the native dependency tree excluded the staged crates.

A full export of the compact chain campaign through Workflow’s `export` command reproduced the launcher’s 12 processed files byte for byte. Re-exporting the phase study with `./physics export` reproduced its figures, data, report page and answers. Both commands reject an existing destination.

## Independent checks

- **Restart and reuse.** Both oscillator methods reproduced 200 steps exactly after a restart at step 200. In separate quick runs, Workflow reused all three tasks of the phase study, both tasks of the uniform capacitor and both tasks of the pulse study. Each repeated study produced byte-identical `answers.json`.
- **Chain and heat.** The full pulse batch preserved translation symmetry at all sampled times across 128 origins. The alternating heat pattern had multipliers −0.8 and −1.2 on opposite sides of the explicit stability threshold.
- **Ising.** The [scaling study](../results/advanced/08-ising/README.md) reproduced the previous estimates, including a critical temperature of 2.251 ± 0.015 and a magnetization exponent of 0.100 ± 0.014. The uncertainty describes the jackknife across the sampled runs. Finite lattice sizes and the temperature window still limit the inference.
- **Fluid.** The new periodic neighbor traversal and force implementation changed individual long trajectories and some estimates relative to the historical run. The [tests](../cases/advanced/10-lennard-jones/model.rs) check periodic images, equal and opposite forces, the energy derivative, cutoff and virial. The [new diffusion estimates](../results/advanced/10-lennard-jones/README.md) agree between displacement and velocity methods within the observed seed variation. Two sizes and three seeds per size leave the bulk extrapolation open.

The [historical comparisons](verification-legacy.md) use older crates, study inputs and launch counters. A confirmed physical step can involve multiple GPU operations, so the two counters cannot be compared directly.
