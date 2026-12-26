# Brownian motion

[All samples](../../README.md) · [Model and method](../../../docs/cases/06-brownian-motion.md) · [Estimates and fit details](estimates.json)

## How much does the observation window change diffusion estimates?

**The velocity integral depends on how long the correlation is observed.** Each of three Workflow replicates followed a thermal ensemble and a cold ensemble with 65,536 particles each. Within a replicate, both analysis branches read the same typed calculation result.

| Estimate | Window in relaxation times | Range across three seeds |
| --- | --- | --- |
| Half the displacement slope | Start at 6 | 1.0006–1.0171 |
| Half the displacement slope | Start at 8 | 1.0000–1.0190 |
| Velocity integral | End at 5 | 0.9973–1.0087 |
| Velocity integral | End at 3 | 0.9508–0.9611 |

At three relaxation times, about 5% of the ideal exponential integral is still in the tail. The consistently lower short-window estimates show that repeating the experiment cannot remove this truncation error. The ranges describe observed variation across the three seeds. They are not confidence intervals.

![Mean squared displacement and thermalization in one replicate](crossover-9746287020644123038.svg)

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| crossover · seed 14915577096469409718 | [CSV](crossover-14915577096469409718.csv) | [SVG](crossover-14915577096469409718.svg) | [Samples](crossover-14915577096469409718-samples.csv) |
| crossover · seed 15877125456079671685 | [CSV](crossover-15877125456079671685.csv) | [SVG](crossover-15877125456079671685.svg) | [Samples](crossover-15877125456079671685-samples.csv) |
| crossover · seed 9746287020644123038 | [CSV](crossover-9746287020644123038.csv) | [SVG](crossover-9746287020644123038.svg) | [Samples](crossover-9746287020644123038-samples.csv) |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run brownian-motion --study crossover
```
