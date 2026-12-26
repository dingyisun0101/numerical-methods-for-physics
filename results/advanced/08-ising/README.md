# Ising model

[All samples](../../README.md) · [Model and method](../../../docs/cases/08-ising.md) · [Estimates and fit details](estimates.json)

## How well can finite lattices resolve critical exponents?

**The largest accepted Binder crossing gave a critical temperature of 2.251 ± 0.015.** The zero-field scan used 252 chains on seven lattice sizes through 64 × 64. Each chain discarded 4,000 sweeps and retained 10,000. The table gives finite-size estimates and leave-one-replica-group-out jackknife standard errors.

| Quantity | Estimate | Standard error |
| --- | ---: | ---: |
| Correlation length exponent ν | 1.156 | 0.273 |
| Magnetization exponent β | 0.100 | 0.014 |
| Susceptibility exponent γ | 1.990 | 0.515 |
| Correlation exponent η | 0.138 | 0.034 |

The heat-capacity fit gave an effective exponent of 0.296. A logarithmic fit also describes the size dependence, so this scan does not resolve the asymptotic exponent α. In the field scan at size 48, the effective δ changed from 22.19 to 15.52 to 11.18 as temperature increased from 2.22 to 2.27 to 2.32. The middle estimate depends strongly on the temperature choice.

The [four-by-four enumeration](enumeration.csv) is a separate control. The integer energy observable agreed with the direct bond sum for one configuration at each of the 15 distinct energy levels. Correct energies alone cannot establish that a larger Markov chain has equilibrated.

![Binder cumulants and susceptibility for seven lattice sizes](scaling.svg)

The [precision comparison](../../../docs/verification.md#what-changes-when-the-study-precision-changes) repeats the same 252 chains with single-precision acceptance decisions and measurements. Seed assignments match, but the sampled trajectories can diverge.

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| scaling | [CSV](scaling.csv) | [SVG](scaling.svg) | Available on rerun |
| field | [CSV](field.csv) | [SVG](field.svg) | Available on rerun |
| enumeration | [CSV](enumeration.csv) | [SVG](enumeration.svg) | Available on rerun |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run ising --study scaling
./physics run ising --study field
./physics run ising --study enumeration
```
