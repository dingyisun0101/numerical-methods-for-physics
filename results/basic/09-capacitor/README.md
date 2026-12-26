# Finite capacitor

[All samples](../../README.md) · [Model and method](../../../docs/cases/09-capacitor.md) · [Estimates and fit details](estimates.json)

## How does fringing affect the spacing law?

**The log–log slope of capacitance against gap was −0.831 over nine spacings.** The ideal infinite-plate approximation predicts −1. For finite plates, field lines extend past the edges. The excess relative to the ideal prediction grew from 7.1% at a gap of 0.0625 to 72.2% at a gap of 1.

The charge and energy estimates agreed within 3.9 × 10⁻¹⁴ across the double-precision sweep. They share the same discretized potential. Agreement tests the charge and energy calculations, while mesh and enclosure studies test different sources of error. The plotted residual tracks the linear solver on one grid.

![Potential on the symmetry axis and conjugate gradient residual](spacing.svg)

All nine spacing solves met their requested residual targets at `f64`. Repeating the sweep at `f32` missed all nine. Read `target_met` and `scaled_residual` alongside the two capacitance estimates. Compensated summation keeps small edge contributions in the energy total.

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| spacing | [CSV](spacing.csv) | [SVG](spacing.svg) | Available on rerun |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run capacitor --study spacing
```
