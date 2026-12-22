# Checking the results

[Project guide](README.md) · [Execution and CUDA setup](execution.md) · [Crate versions](suite.md)

## Reproduce one comparison

Run these from the repository root and save the two output directory names printed by the launcher.

```sh
./physics run quantum-tunneling validation --study free-spectrum
./physics run quantum-tunneling validation --study free-spectrum --require-gpu
python3 tools/compare.py runs/results/CPU_RUN_ID runs/results/GPU_RUN_ID --require-dispatch
```

Replace the two example IDs. The optional [comparison tool](../tools/compare.py) uses Python 3.10 or later and its standard library. The launcher and the study analyses use Rust. For a complete campaign, omit `--study free-spectrum` in both runs. Omit `--require-dispatch` when checking a case whose operations may stay on CPU.

The checker requires the same study names, exact controls and seeds, CPU and mixed execution records, device presence on every mixed trajectory, matching launch totals and parseable SVGs. It compares fits, metrics and sampled curves. It uses absolute tolerance 1e−10 near zero and relative tolerance 1e−9 elsewhere. These are double-precision regression tolerances for these fixed inputs. They say nothing about discretization error or statistical uncertainty. A stochastic implementation that changes the random stream or update order would need a separate distributional comparison.

## Local verification

**All 30 campaigns completed in each mode.** The 44 studies contained 541 trajectories per mode. In 43 studies the exported scientific values matched exactly and the mixed build ran the numerical work on CPU. The remaining study, `free-spectrum`, used CUDA. Its maximum absolute difference across the compared outputs was 3.99e−15. Both `--gpu` and `--require-gpu` recorded 544 callbacks on this study. The paired comparison uses the strict run.

The test machine has a Core i9-13900KF, 32 logical CPUs, 30.6 GiB of RAM and a GeForce RTX 4090. During campaign verification, the jobs shared an affinity mask of eight logical CPUs. Each campaign process and its workers had a combined memory ceiling of 4 or 5 GiB. Concurrent verification and build scopes had a combined ceiling of at most 14 GiB. Only one mixed run was active at a time. A private CUDA MPS service limited clients to 50% active threads and 8 GiB of device memory. The thread limit constrains available GPU resources. It does not measure instantaneous utilization.

The 28 tests passed in the CPU and CUDA builds, including the check of all study plans. The tests were repeated with only the staged project files and a local cache of registry packages. The CPU build used the default policy. The CUDA build used `--require-gpu` and a locally installed cuFFT library. All calculations used double precision. The small demonstrations selected CPU for the numerical work even with a device admitted. The 32,768-point, 128-step `free-spectrum` validation recorded **544 CUDA launch callbacks**. Its phase errors relative to direct free evolution were about 2.66e−14 on CPU and 3.05e−14 in mixed mode. These counts include provider callbacks and do not give a speedup.

The [study-by-study record](results/verification.json) lists the number of trajectories per mode, mixed launch callbacks and largest absolute numerical difference across each pair. The two policies use the same model parameters. During validation we raised the campaign disk allowance after the initial multi-study captures exceeded 2 GiB, removed debug symbols from the development runner and refined the plot labels. The disk and chart changes leave the numerical update rules unchanged.

## Numerical observations

The following results use the supplied inputs and reduced units. They are intended as reproducible checks on the methods.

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

## Three refinement checks

- **Heat.** The alternating mode changed by a factor of −0.8 per step at ratio 0.45 and −1.2 at 0.55. Both flip sign. Only the second grows in magnitude.
- **Barrier.** Doubling the domain left the reported transmission unchanged to eight decimal places. At the smaller step of 0.04, reducing grid spacing from 0.25 to 0.125 changed transmission from 0.04462 to 0.04557. Domain size alone would give an overly optimistic impression of the accuracy.
- **Capacitor.** The smooth reference error fell from 0.001109 to 0.000278 to 0.0000696 on successively doubled grids. For sharp finite plates the two capacitance estimates agreed on each grid, yet the estimated capacitance moved from 5.7533 to 5.6460 to 5.5947. The charge and energy calculations share a spatial discretization.

The `resonances` scan found a sampled maximum at incident energy 2.88 for both packet widths. Transmission increased from 0.968 at width parameter 4 to 0.989 at 7. The neighboring energies are 2.42 and 3.38. A denser scan is needed to localize the maximum.

## How much did the Ising study resolve?

```sh
./physics run ising validation
./physics run ising investigation
```

The [scaling study](../cases/08-ising/campaigns/investigation/studies/scaling/wf_configs/parameters.json) used sizes 6, 8, 12, 16 and 24, seven temperatures and four independent chains per point. Each chain discarded 1,800 sweeps and recorded 4,800. The estimate uses the largest available pair with a unique directed crossing. The other sizes enter the exponent fits. The table gives the leave-one-replica-out jackknife standard error over four groups. Removing the smallest size tests a separate source of sensitivity.

| Estimate | All sizes | Jackknife error | Omit size 6 |
| --- | ---: | ---: | ---: |
| $T_c$ | 2.2805 | 0.0141 | 2.2805 |
| $\nu$ | 1.042 | 0.169 | 1.015 |
| $\beta$ | 0.137 | 0.006 | 0.139 |
| $\gamma$ | 1.857 | 0.344 | 1.831 |
| $\eta$ | 0.191 | 0.025 | 0.191 |

The magnetization and susceptibility ratios were 0.1315 and 1.7816. The susceptibility uses absolute-magnetization fluctuations. The correlation fit for $\eta$ uses only the largest lattice at distances 2 through 8. Dropping size 6 leaves that fit unchanged. The dynamic exponents for absolute magnetization and energy were 1.80 and 1.39 under sequential Metropolis updates. Treat both as exploratory.

Two static exponents remain poorly resolved. The peak heat-capacity fit produced an effective size power of 0.412. The logarithmic and weak-power fits had similar root-mean-square residuals of 0.0280 and 0.0258. These sizes cannot determine the asymptotic $\alpha$. The [field study](../cases/08-ising/campaigns/investigation/studies/field/wf_configs/parameters.json) gave $\delta$ estimates of 11.47, 8.33 and 11.02 at temperatures 2.22, 2.27 and 2.32. The sign-reversal check shows substantial disagreement for some weak fields. The bracket and finite sizes do not isolate a stable critical field law. Compare with the [exact benchmarks and fit definitions](cases/08-ising.md).

The minimum effective sample size for absolute magnetization was about 18 despite 4,800 measured sweeps. The largest change between the two half-chain means was 0.147. Longer runs and larger lattices would help distinguish slow equilibration from finite-size effects.

The public [scaling table](results/ising-scaling.csv) and [field table](results/ising-field.csv) give means of the chain-level estimators at each design point. Blank cells indicate an unresolved estimator for at least one chain. The [scaling fits](results/ising-scaling-fits.json) and [field fits](results/ising-field-fits.json) include the individual crossings, omitted-size sensitivity and field reversal checks.

The JSON summaries retain fits, sensitivity checks and per-chain diagnostics. In the scaling summary, `collapse_x_m_chi_abs` gives scaled temperature, magnetization and susceptibility per chain. In the sample table, `spin sums` gives the bond sum and signed magnetization in measurement order. The separate `magnetization` curve gives sweep index and magnetization per site.
