# Coupled chain

[All samples](../../README.md) · [Model and method](../../../docs/cases/02-coupled-chain.md) · [Estimates and fit details](estimates.json)

## Does translating the source change the wave?

**All 128 translated pulses matched the shifted reference exactly at the sampled times.** The periodic chain has identical masses and springs, so shifting the source by one site should shift the whole solution by one site. This gives a check on the column ordering and boundary conditions in a batched update.

The low-frequency fit gave a sound speed of 0.99871 in lattice units. The packet traveled more slowly, at 0.70882, close to the group-velocity prediction of 0.70711 at its carrier. The paired mixed run recorded 3,072 confirmed GPU steps and matched the CPU measurements. This comparison measures numerical agreement only.

![Dispersion estimates and density of states on the ring](pulse.svg)

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| pulse | [CSV](pulse.csv) | [SVG](pulse.svg) | Available on rerun |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run coupled-chain --study pulse
```
