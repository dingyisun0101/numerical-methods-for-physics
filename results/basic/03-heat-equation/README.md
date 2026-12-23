# Heat equation

[All samples](../../README.md) · [Model and method](../../../docs/cases/03-heat-equation.md) · [Estimates and fit details](estimates.json)

## When does an alternating temperature pattern grow?

**Both alternating patterns change sign at each step. Only one grows.** At a diffusion ratio of 0.45, the multiplier was −0.8. At 0.55 it was −1.2. The magnitude crossing one explains the instability. Comparing the stencil with a separately propagated scalar field gave maximum final site errors of 1.90 × 10⁻¹⁹ and 1.36 × 10⁻¹², respectively.

A different check uses the twelve decay rates in [relaxation.csv](relaxation.csv). The fitted wave-number exponent was 1.99983. Restricting the fit to low wave numbers gave 1.99998, closer to the continuum prediction of two.

![Temperature contrast and a spatial profile for the alternating mode](alternating.svg)

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| alternating | [CSV](alternating.csv) | [SVG](alternating.svg) | Available on rerun |
| relaxation | [CSV](relaxation.csv) | [SVG](relaxation.svg) | Available on rerun |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run heat-equation --study alternating
./physics run heat-equation --study relaxation
```
