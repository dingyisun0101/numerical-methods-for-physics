# 03 · Heat flow on a ring

[Previous](07-kepler.md) · [Basic usage](../README.md#basic-usage) · [Sample results](../../results/basic/03-heat-equation/README.md) · [All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](05-quantum-wells.md)

**How rapidly does a temperature contrast disappear?** Estimate thermal diffusivity $D$ and the dynamic exponent $z$ from decaying modes. Recover the same $D$ independently from a spreading pulse.

## Run the experiments

```sh
./physics run heat-equation
```

1,024 sites, twelve relaxation modes and three pulse domains. Open `index.html` in the printed results directory for the numbers, plots and data tables. Add `--quick` for a compact run of the same campaign.

**[thermal-diffusion](../../cases/basic/03-heat-equation/campaigns/thermal-diffusion/campaign.json)** · Can mode decay and pulse spreading recover the same diffusion law?

Study inputs include [`cooling`](../../cases/basic/03-heat-equation/campaigns/thermal-diffusion/studies/cooling/wf_configs/parameters.json), [`alternating`](../../cases/basic/03-heat-equation/campaigns/thermal-diffusion/studies/alternating/wf_configs/parameters.json), [`grid`](../../cases/basic/03-heat-equation/campaigns/thermal-diffusion/studies/grid/wf_configs/parameters.json), [`relaxation`](../../cases/basic/03-heat-equation/campaigns/thermal-diffusion/studies/relaxation/wf_configs/parameters.json), [`spreading`](../../cases/basic/03-heat-equation/campaigns/thermal-diffusion/studies/spreading/wf_configs/parameters.json).

[Core algorithm](../../cases/basic/03-heat-equation/algorithm.rs) · [Simulation](../../cases/basic/03-heat-equation/simulation.rs) · [Settings](../../cases/basic/03-heat-equation/model.rs) · [Analysis](../../cases/basic/03-heat-equation/analysis.rs) · [Output files](../workflow-and-campaigns.md) · [GPU options](../execution.md)

Compare `advance` with `amplification`. One acts on neighboring cells and
the other acts on Fourier modes. The alternating-mode check evaluates its
own recurrence so a shared implementation cannot mask a stencil error.

The supplied runs set the diffusivity to one. `forward` applies the periodic stencil. `midpoint` and `exact` reuse the Fourier multipliers of the discrete Laplacian. Use `"mode": {"profile":"pulse"}` for a localized pulse. A tagged positive integer such as `"mode": {"mode":2}` selects a cosine mode. A pulse has a variance slope, so its result omits the single-mode rate and multiplier. Only `relaxation` varies the wave number to fit an exponent. Check `one_step` against `expected` for nonzero modes. Compare `low_q_exponent` with `dynamic_exponent` to see the effect of the upper wave-number cutoff.

![Three methods give slightly different diffusivities as a sinusoidal temperature profile relaxes.](../figures/03-heat-equation.svg)

*Compact CPU result from the `cooling` study in reduced units.*

## Model

A homogeneous ring of circumference $L$ has no sources or losses. Its temperature satisfies $\partial_t T=D\,\partial_x^2T$, with $D>0$ in length squared per time and periodic boundaries. Use the positive [difference operator](../ring-modes.md) $K$ with spacing $a=L/N$. Then $\dot T=-DKT$ on the grid.

Start with $T(x,0)=T_0+A\cos(qx)$, where $q=2\pi j/L$ and $j\ne0$. The continuum contrast decays at rate $Dq^2$. On the grid the rate is $D\lambda_j$. Preserve the mean temperature.

## One update on the ring

The [site rule](../../cases/basic/03-heat-equation/algorithm.rs) reads three temperatures at the same time. With $r=Dh/a^2$, the center changes by $r(T_{i-1}+T_{i+1}-2T_i)$. The [simulation](../../cases/basic/03-heat-equation/simulation.rs) binds the initial temperatures as one periodic column in the [study precision](../execution.md#choose-precision). A separate output buffer makes all updates simultaneous. A unit pulse at site zero with $r=1/4$ leaves half its heat there and sends a quarter to each neighbor, including the last site.

Use `./physics run heat-equation` for the complete campaign. CUDA applies the forward stencil or the spectral multipliers. The midpoint and exact methods reuse one Fourier plan. They multiply the initial Wishbone spectrum by the full time multiplier at each sample, then perform the inverse transform on the CPU. For a strict device check, run `./physics run heat-equation --study alternating --require-mixed`. Each forward trajectory should show a Wishbone `stencil` count with one confirmed step per physical update. The solver observes the field after each step, so a positive GPU count establishes dispatch without measuring speedup.

## A periodic field as a check on the stencil

Run `./physics run heat-equation --study alternating`. At the highest spatial frequency, each neighbor has the opposite sign from the center. The forward update therefore multiplies the field by $1-4r$. The solver independently multiplies a scalar amplitude by this factor once per step, restores the alternating signs, and compares the result with every cell of the evolved ring. The test suite also checks both sides of the stability limit by comparing the full field against the independent scalar multiplier raised to the fifth power. The final `field_error` is the largest absolute difference over all sites. Check the one-step factors of −0.8 and −1.2 in `answers.json`. Agreement in the second case confirms that the unstable mode grows as predicted.

## Experiments and further checks

1. **One mode, three integrators.** For step $h$ use forward Euler, Crank–Nicolson and exact propagation of each discrete Fourier mode. For $s=hD\lambda_j$ the expected one-step factors are

$$
g_{\mathrm{FE}}=1-s,\qquad g_{\mathrm{CN}}=\frac{1-s/2}{1+s/2},\qquad g_{\mathrm{Fourier}}=e^{-s}.
$$

For Crank–Nicolson, factor $I+hDK/2$ once per fixed grid and step, then solve against $(I-hDK/2)T_n$. Repeat with finer time steps at fixed grid. Refine the spatial grid separately at fixed physical wave number.

2. **Stability.** Excite the alternating mode on an even grid. Compare $Dh/a^2=0.45$ and $0.55$ over a short interval. Forward Euler predicts multipliers $-0.8$ and $-1.2$. Recover the stability boundary $Dh/a^2=1/2$. A negative multiplier can produce alternating signs even when bounded. [Finite-difference analysis](https://courses.lsa.umich.edu/krasny/wp-content/uploads/sites/202/2025/07/math572_notes.pdf#page=51) explains the explicit stability restriction.
3. **Relaxation law.** Fit contrast against time while it is resolved. Estimate $D$ from the fitted rates against $\lambda_j$. Independently fit the continuum long-wavelength relation $\tau_q\propto |q|^{-z}$ with $\tau_q$ the relaxation time. Test $z=2$ as the upper wave-number cutoff decreases.
4. **Pulse spreading.** Start with a narrow Gaussian excess above a constant baseline. Normalize that excess to measure its variance about the pulse center. Fit $\sigma^2(t)-\sigma^2(0)=2Dt$ before the periodic tails overlap appreciably. Repeat on a longer ring to check this window.

## Checks and publication

Show a temperature space-time map, the stability boundary and the log-log relaxation plot. Compare the two diffusivity estimates and quantify their grid, step and fit-window dependence. Distinguish this thermal coefficient from the [self-diffusion of particles](10-lennard-jones.md).
