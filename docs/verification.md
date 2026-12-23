# Checking the results

[Project guide](README.md) · [Sample results](../results/README.md) · [Execution and CUDA setup](execution.md) · [Crate versions](suite.md)

## Reproduce one comparison

Run these from the repository root and save the two output directory names printed by the launcher.

```sh
./physics run quantum-tunneling --study free-spectrum
./physics run quantum-tunneling --study free-spectrum --require-gpu
python3 tools/compare.py runs/results/CPU_RUN_ID runs/results/GPU_RUN_ID --require-dispatch
```

Replace the two example IDs. The optional [comparison tool](../tools/compare.py) uses Python 3.10 or later and its standard library. The launcher and the study analyses use Rust. For a complete campaign, omit `--study free-spectrum` in both runs. Omit `--require-dispatch` when checking a case whose operations may stay on CPU.

For current exports the checker also validates the offline report links, estimates and execution metadata. It requires the same study names, exact controls and seeds, CPU and mixed execution records, device presence on every mixed trajectory, matching launch totals and parseable SVGs. It compares fits, metrics and sampled curves. It uses absolute tolerance 1e−10 near zero and relative tolerance 1e−9 elsewhere. These are double-precision regression tolerances for these fixed inputs. They say nothing about discretization error or statistical uncertainty. A stochastic implementation that changes the random stream or update order would need a separate distributional comparison.

## Checks for the upgraded cases

The current plans still contain **10 models, 11 campaigns and 44 studies**. They expand to 876 simulation tasks in the full profile and 543 in the compact profile. Only the Brownian crossover count changed. Its three graph replicates replace one trajectory. Each chain pulse batch counts as one simulation task.

For the five changed studies, the [paired results](../results/reference/upgrades.json) give the run IDs, estimates, numerical launch counts and differences. To repeat a check, substitute the model and study below into both commands above. Use `--require-dispatch` for the full chain pulse. The calculations used the same resource ceilings as the large reference runs below.

| Study | What to check in the report | Full CPU result |
| --- | --- | --- |
| `harmonic-oscillator --study phase` | Restart from a serialized state at step 200 | Both integrators reproduced the next 200 steps bit for bit |
| `coupled-chain --study pulse` | Compare 128 origins with translations of one reference pulse | Largest displacement difference 9.87 × 10⁻¹⁵ |
| `heat-equation --study alternating` | Compare every final site with an independently advanced scalar field | Largest differences 1.90 × 10⁻¹⁹ and 1.36 × 10⁻¹² at ratios 0.45 and 0.55 |
| `brownian-motion --study crossover` | Follow the two estimates through three independent replicates | Moving the displacement fit start from six to eight relaxation times changed the estimates by at most 0.00189 |
| `ising --study enumeration` | Compare a representative of every distinct energy with the integer observable | All 15 levels agreed exactly at each of three temperatures |

Both builds passed 33 tests. Across these five studies, all 11 simulation tasks produced identical numerical values in the compared summaries, fits, estimates and CSV tables. Strict mixed mode initialized CUDA on every task. Only the chain dispatched numerical work to the RTX 4090, with **5,152 launch callbacks**. The launch count establishes that some operations used the device. No speedup was measured.

The shorter Brownian velocity integral gave 0.951–0.961 across the three replicates, below the five-relaxation-time estimates of 0.997–1.009. For the exponential equilibrium correlation, a cutoff at three relaxation times omits a fraction $e^{-3}$ of the ideal integral. This illustrates a systematic error that repeating the graph alone cannot remove.

The [reuse check](execution.md#reuse-completed-tasks) accepted both oscillator trajectories and their analysis. Supplying that same source for the heat study reused zero of three tasks. Only the new heat products appeared in the second report. Re-exporting each run from a copy of the store reproduced every report file byte for byte.

The five corresponding `--quick` campaigns also ran end to end on CPU. Their 20 studies produced 22 sets of plots and tables because the three Brownian replicates each have their own files. The other five models were checked at the plan level in this round. The earlier results below cover their full campaigns.

## Large reference runs before the upgrades

Run `./physics run MODEL` with a name from the [command table](../README.md). Each objective has a distinct run ID, offline report and set of measurements. The [full results](../results/reference/full.json) from revision `9ddbf2b` predate the checks above and contain estimates, per-study dispatch counts and CPU versus mixed comparisons. Each independent simulation or stationary solve counts once. The separate analysis tasks do not add trajectories.

**Resource limits.** The runs shared nine of the 32 logical CPUs on a Core i9-13900KF and a combined memory ceiling of 14.5 GiB on a 30.6 GiB host. One private CUDA MPS service limited clients on the RTX 4090 to 60% active threads and a 13.5 GiB device memory budget. Those are ceilings. The engine schedules independent CPU trajectories within its phase and thread limits. A task using the mixed backend holds the entire visible CPU budget while it runs, including for operations that stay on CPU.

| Objective | Trajectories per mode | Measurements from the full CPU run |
| --- | ---: | --- |
| Period scaling | 172 | At step 0.0125, symplectic Euler gave mass and stiffness exponents of 0.500007 and −0.500007 |
| Wave transport | 10 | Sound speed 0.999677 and packet group speed 0.708971 on the largest chain |
| Thermal diffusion | 44 | Decay-rate exponent 1.99983 across twelve modes and diffusivity 1.00000 in all three pulse domains |
| Barrier transmission | 54 | Transmitted probability 0.04778 at width 2. The accepted widths gave a log slope of −1.819 |
| Tunnel splitting | 35 | Transfer period 67.1653 against 67.1633 from the energy gap |
| Particle diffusion | 37 | Mean ratio of measured to reference diffusivity 1.00090 |
| Orbital laws | 58 | Period exponent 1.500007 and inferred gravitational parameter 1.000001 |
| Critical behavior | 411 | Largest accepted Binder crossing 2.251 ± 0.015 with substantial autocorrelation |
| Finite-plate capacitance | 26 | Both charge and energy gave 5.56969. The spacing exponent was −0.831 |
| Equation of state | 19 | At density 0.6, the mean pressure rose from 0.451 to 1.382 as the target temperature rose from 0.9 to 1.3 |
| Self-diffusion | 8 | At 512 particles, displacement and velocity correlations gave 0.1797 ± 0.0052 and 0.1778 ± 0.0051 across three seeds |

### Numerical sensitivity

**Transmission.** The [packet scan](../results/advanced/04-quantum-tunneling/resonances.csv) has a sampled peak at energy 3.00125 for σ = 4 and 2.88 for σ = 7. The width-2 continuum packet average was 0.04616. At fixed spacing 0.03125 and time step 0.04, increasing the domain length from 256 through 512 to 1,024 gave 0.04850, 0.04801 and 0.04766. The separate grid study also showed nonmonotonic changes. The two backends agree much more closely than these changes. Treat the attenuation slope as a finite-grid estimate. Time-step refinement and further boundary checks are needed for a precise continuum result.

![Time-resolved scattering and the sampled transmission maxima for two packet widths.](../results/advanced/04-quantum-tunneling/resonances.svg)

**Critical behavior.** The [252 individual chains](../results/advanced/08-ising/scaling.csv) give unique directed Binder crossings for the 8/16, 12/24 and 32/64 size pairs at 2.2659, 2.2738 and 2.2509. The largest accepted pair sets the fit temperature. These are exploratory estimates. At temperature 2.27 the four 64 × 64 chains have approximately 38, 6, 4 and 15 effective samples of absolute magnetization from 10,000 recorded sweeps each. The largest change between the first and second half means is 0.32. Longer independent chains are needed to distinguish sampling error from size dependence.

![Binder cumulants and absolute-magnetization susceptibility for seven sizes on the larger grid.](../results/advanced/08-ising/scaling.svg)

| Quantity | Estimate | Jackknife standard error |
| --- | ---: | ---: |
| Critical temperature | 2.251 | 0.015 |
| Correlation length exponent ν | 1.16 | 0.27 |
| Magnetization exponent β | 0.100 | 0.014 |
| Susceptibility exponent γ | 1.99 | 0.51 |
| Correlation exponent η | 0.138 | 0.034 |
| Effective size power of the heat-capacity peak | 0.296 | 0.028 |

Each jackknife fit omits one replica index across the grid. The heat-capacity log fit and weak-power fit have residuals of 0.045 and 0.050, respectively. The data cannot establish an asymptotic heat-capacity exponent. The [separate field measurements](../results/advanced/08-ising/field.csv) give effective δ values of 22.19, 15.52 and 11.18 at temperatures 2.22, 2.27 and 2.32 on the 48 × 48 lattice. This temperature sensitivity limits the critical interpretation of the middle value. The [Ising guide](cases/08-ising.md) defines the estimators and exact comparison values.

**Transport.** In the 216-particle fluid the corresponding estimates were 0.1649 and 0.1705. The larger box shifts the displacement estimate appreciably. The quoted standard errors measure scatter across seeds at fixed size. Box-size and lag-window effects remain separate.

### Reproducibility checks

All 11 campaigns completed in CPU and strict mixed modes. The strict runs initialized CUDA on every trajectory and used a loadable double-precision cuFFT library for wave propagation. All 54 wave-packet trajectories dispatched to the GPU. Across their seven studies, the measurements recorded 374,880 launch callbacks with a maximum absolute difference of 2.17 × 10⁻¹³ between CPU and mixed outputs. The other 37 studies recorded zero GPU launches and matched exactly across the compared measurements, fits and samples. Launch counts alone do not measure speedup.

Both builds passed 31 tests, including the 44 study plans in each profile. That full matrix contained 874 trajectories per mode. Its compact plans contained 541. A separate compact pulse run reproduced the exported report, estimates, tables and plot byte for byte using `./physics export`. A second export to an existing directory failed as intended.

## Compact reference results from the previous release

The following measurements and the case guide figures come from the original project at `c76fa58`. Use `--quick` for the corresponding parameter sets under the current objectives.

The earlier release grouped these studies into 30 runs per mode. The 44 studies contained 541 trajectories per mode. In 43 studies the exported scientific values matched exactly and the mixed build ran the numerical work on CPU. The remaining study, `free-spectrum`, used CUDA. Its maximum absolute difference across the compared outputs was 3.99e−15. Both `--gpu` and `--require-gpu` recorded 544 callbacks on this study. The paired comparison uses the strict run.

The test machine has a Core i9-13900KF, 32 logical CPUs, 30.6 GiB of RAM and a GeForce RTX 4090. During campaign verification, the jobs shared an affinity mask of eight logical CPUs. Each campaign process and its workers had a combined memory ceiling of 4 or 5 GiB. Concurrent verification and build scopes had a combined ceiling of at most 14 GiB. Only one mixed run was active at a time. A private CUDA MPS service limited clients to 50% active threads and 8 GiB of device memory. The thread limit constrains available GPU resources. It does not measure instantaneous utilization.

The 28 tests from that release passed in the CPU and CUDA builds, including the check of all study plans. The tests were repeated with only the staged project files and a local cache of registry packages. The CPU build used the default policy. The CUDA build used `--require-gpu` and a locally installed cuFFT library. All calculations used double precision. The small demonstrations selected CPU for the numerical work even with a device admitted. The 32,768-point, 128-step `free-spectrum` validation recorded **544 CUDA launch callbacks**. Its phase errors relative to direct free evolution were about 2.66e−14 on CPU and 3.05e−14 in mixed mode. These counts include provider callbacks and do not give a speedup.

The [study-by-study record](../results/reference/verification.json) lists the number of trajectories per mode, mixed launch callbacks and largest absolute numerical difference across each pair. The two policies use the same model parameters. During validation we raised the campaign disk allowance after the initial multi-study captures exceeded 2 GiB, removed debug symbols from the development runner and refined the plot labels. The disk and chart changes leave the numerical update rules unchanged.

### Compact numerical observations

The following results use the compact inputs and reduced units. They are intended as reproducible checks on the methods.

| Project | Observation | Interpretation |
| --- | --- | --- |
| [Spring](cases/01-harmonic-oscillator.md) | At step 0.0125, symplectic Euler gave mass and stiffness exponents 0.500007 and −0.500007 | The fit leaves both powers free. |
| [Chain](cases/02-coupled-chain.md) | The fitted wave speed increased from 0.97941 at 32 sites to 0.99770 at 96 sites | The lowest two wave numbers approach the acoustic limit of one. |
| [Heat](cases/03-heat-equation.md) | The rate exponent was 1.9854 over six modes and 1.9944 over the three lowest | Shorter wavelengths resolve the difference between the continuum and the grid. |
| [Barrier](cases/04-quantum-tunneling.md) | Transmission was 0.04436 at width 2. The four accepted widths gave a log slope of −2.101 | The single-energy prediction is −2.227. Finite bandwidth and grid errors remain. |
| [Wells](cases/05-quantum-wells.md) | Left-probability crossings gave a period of 61.9739. The eigenvalue gap predicts 61.9722 | The independent midpoint solve preserves the oscillation to about three parts in 100,000. |
| [Brownian motion](cases/06-brownian-motion.md) | In the demonstration, displacement and velocity correlations gave diffusion estimates of 1.053 and 0.956 | The continuum value is one. Both finite-time estimates have sampling error. |
| [Kepler](cases/07-kepler.md) | The fitted period varied with measured axis to the power 1.50013 | The nominal exponent is 1.5. The demonstration also resolves artificial periapsis precession. |
| [Ising](cases/08-ising.md) | Three Binder crossings ranged from 2.2601 to 2.2841 | Finite-size drift and sampling error limit the precision. See the estimates below. |
| [Capacitor](cases/09-capacitor.md) | Charge and energy both gave 5.7533 on the demonstration grid. The spacing sweep gave an exponent of −0.7974 | Finite plates and a grounded enclosure depart from the ideal inverse-gap law. |
| [Fluid](cases/10-lennard-jones.md) | In the 64-particle demonstration the two diffusion estimates were 0.133 and 0.146 | The integration window and finite box matter. A production transport result needs longer sampling. |

### Three compact refinement checks

- **Heat.** The alternating mode changed by a factor of −0.8 per step at ratio 0.45 and −1.2 at 0.55. Both flip sign. Only the second grows in magnitude.
- **Barrier.** Doubling the domain left the reported transmission unchanged to eight decimal places. At the smaller step of 0.04, reducing grid spacing from 0.25 to 0.125 changed transmission from 0.04462 to 0.04557. Domain size alone would give an overly optimistic impression of the accuracy.
- **Capacitor.** The smooth reference error fell from 0.001109 to 0.000278 to 0.0000696 on successively doubled grids. For sharp finite plates the two capacitance estimates agreed on each grid, yet the estimated capacitance moved from 5.7533 to 5.6460 to 5.5947. The charge and energy calculations share a spatial discretization.

The `resonances` scan found a sampled maximum at incident energy 2.88 for both packet widths. Transmission increased from 0.968 at width parameter 4 to 0.989 at 7. The neighboring energies are 2.42 and 3.38. A denser scan is needed to localize the maximum.

### How much did the compact Ising study resolve?

```sh
./physics run ising --quick
```

The [scaling study](../cases/advanced/08-ising/campaigns/critical-behavior/studies/scaling/wf_configs/quick.json) used sizes 6, 8, 12, 16 and 24, seven temperatures and four independent chains per point. Each chain discarded 1,800 sweeps and recorded 4,800. The estimate uses the largest available pair with a unique directed crossing. The other sizes enter the exponent fits. The table gives the leave-one-replica-out jackknife standard error over four groups. Removing the smallest size tests a separate source of sensitivity.

| Estimate | All sizes | Jackknife error | Omit size 6 |
| --- | ---: | ---: | ---: |
| $T_c$ | 2.2805 | 0.0141 | 2.2805 |
| $\nu$ | 1.042 | 0.169 | 1.015 |
| $\beta$ | 0.137 | 0.006 | 0.139 |
| $\gamma$ | 1.857 | 0.344 | 1.831 |
| $\eta$ | 0.191 | 0.025 | 0.191 |

The magnetization and susceptibility ratios were 0.1315 and 1.7816. The susceptibility uses absolute-magnetization fluctuations. The correlation fit for $\eta$ uses only the largest lattice at distances 2 through 8. Dropping size 6 leaves that fit unchanged. The dynamic exponents for absolute magnetization and energy were 1.80 and 1.39 under sequential Metropolis updates. Treat both as exploratory.

Two static exponents remain poorly resolved. The peak heat-capacity fit produced an effective size power of 0.412. The logarithmic and weak-power fits had similar root-mean-square residuals of 0.0280 and 0.0258. These sizes cannot determine the asymptotic $\alpha$. The [field study](../cases/advanced/08-ising/campaigns/critical-behavior/studies/field/wf_configs/quick.json) gave $\delta$ estimates of 11.47, 8.33 and 11.02 at temperatures 2.22, 2.27 and 2.32. The sign-reversal check shows substantial disagreement for some weak fields. The bracket and finite sizes do not isolate a stable critical field law. Compare with the [exact benchmarks and fit definitions](cases/08-ising.md).

The minimum effective sample size for absolute magnetization was about 18 despite 4,800 measured sweeps. The largest change between the two half-chain means was 0.147. Longer runs and larger lattices would help distinguish slow equilibration from finite-size effects.

The public [scaling table](../results/reference/ising-scaling.csv) and [field table](../results/reference/ising-field.csv) give means of the chain-level estimators at each design point. Blank cells indicate an unresolved estimator for at least one chain. The [scaling fits](../results/reference/ising-scaling-fits.json) and [field fits](../results/reference/ising-field-fits.json) include the individual crossings, omitted-size sensitivity and field reversal checks.

The JSON summaries retain fits, sensitivity checks and per-chain diagnostics. In the scaling summary, `collapse_x_m_chi_abs` gives scaled temperature, magnetization and susceptibility per chain. In the sample table, `spin sums` gives the bond sum and signed magnetization in measurement order. The separate `magnetization` curve gives sweep index and magnetization per site.
