# Quantum tunneling

[All samples](../../README.md) · [Model and method](../../../docs/cases/04-quantum-tunneling.md) · [Estimates and fit details](estimates.json)

## How does packet width affect the transmission peak?

**The largest sampled transmission moved from energy 3.00125 to 2.88 when the initial width increased from 4 to 7.** The corresponding transmitted fractions were 0.9778 and 0.9905. Compare rows at fixed width before selecting the maximum.

A finite packet samples a range of momenta. The plot compares that packet with a prediction averaged over its momentum distribution. The two maxima locate peaks on the sampled energy grid. A finer scan would be needed to resolve their positions between grid points.

![Scattering probabilities and transmission curves at two packet widths](resonances.svg)

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| resonances | [CSV](resonances.csv) | [SVG](resonances.svg) | Available on rerun |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run quantum-tunneling --study resonances
```
