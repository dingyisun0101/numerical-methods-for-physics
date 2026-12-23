# Quantum wells

[All samples](../../README.md) · [Model and method](../../../docs/cases/05-quantum-wells.md) · [Estimates and fit details](estimates.json)

## Can a stationary calculation predict a transfer time?

**The energy gap predicted a transfer period of 67.1633.** The independent time evolution gave 67.1653, a relative difference of about 0.003%. The gap between the two lowest stationary levels was 0.09355 in the model’s reduced units.

The right panel tracks the probability in one well. Use successive crossings in the same direction to measure a complete cycle. A crossing in the opposite direction would measure only part of the cycle. Agreement checks the two numerical methods at this resolution. The spatial grid and time step still need independent refinement.

![Stationary states and time-dependent transfer probability](transfer.svg)

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| transfer | [CSV](transfer.csv) | [SVG](transfer.svg) | [Samples](transfer-samples.csv) |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run quantum-wells --study transfer
```
