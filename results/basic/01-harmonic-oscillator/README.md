# Harmonic oscillator

[All samples](../../README.md) · [Model and method](../../../docs/cases/01-harmonic-oscillator.md) · [Estimates and fit details](estimates.json)

## Does a correct period guarantee a stable orbit?

**The fitted period law is accurate even when the orbit drifts.** Across 144 trajectories, the symplectic fit at step 0.0125 gave a mass exponent of 0.500007 and a stiffness exponent of −0.500007. The two panels show slices of this joint fit with one parameter held fixed.

At step 0.05, forward Euler increased the energy to 2.715 times its initial value in 400 steps. Symplectic Euler stayed between 0.976 and 1.026. The [phase portrait](phase.svg) shows why checking the period alone would miss this error. Both methods reproduced the final 200 steps exactly after restoring the state at step 200. That agreement checks the restart procedure, while the energy drift tests the integrator.

![Period against mass and stiffness for two Euler methods](period-law.svg)

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| phase | [CSV](phase.csv) | [SVG](phase.svg) | [Samples](phase-samples.csv) |
| period-law | [CSV](period-law.csv) | [SVG](period-law.svg) | Available on rerun |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run harmonic-oscillator --study phase
./physics run harmonic-oscillator --study period-law
```
