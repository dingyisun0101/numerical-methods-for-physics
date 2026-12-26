# Lennard-Jones fluid

[All samples](../../README.md) · [Model and method](../../../docs/cases/10-lennard-jones.md) · [Estimates and fit details](estimates.json)

## What do the pressure and transport campaigns measure?

**Pressure and diffusion answer two independent questions.** The equation-of-state campaign used 343 particles and three seeds per state. At density 0.6, raising the target temperature from 0.9 to 1.3 raised the mean pressure from 0.463 ± 0.017 to 1.367 ± 0.026.

The self-diffusion campaign held density at 0.6 and initial temperature at 1.1. The two columns below use the slope of the mean squared displacement and the integral of the velocity autocorrelation. Uncertainties are standard errors across three seeds.

| Particles | Displacement | Velocity integral |
| ---: | ---: | ---: |
| 216 | 0.1786 ± 0.0078 | 0.1826 ± 0.0075 |
| 512 | 0.1759 ± 0.0053 | 0.1731 ± 0.0036 |

Both estimators agree within the observed seed uncertainty for each box. Three seeds and two box sizes give little evidence for the direction of a size effect. More independent runs and larger systems would help resolve that trend.

![Radial distribution and mean squared displacement in the transport study](transport.svg)

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| equation-of-state | [CSV](equation-of-state.csv) | [SVG](equation-of-state.svg) | Available on rerun |
| transport | [CSV](transport.csv) | [SVG](transport.svg) | Available on rerun |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run lennard-jones --study equation-of-state
./physics run lennard-jones --study transport
```
