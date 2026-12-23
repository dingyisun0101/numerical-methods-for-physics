# Kepler orbits

[All samples](../../README.md) · [Model and method](../../../docs/cases/07-kepler.md) · [Estimates and fit details](estimates.json)

## How does the measured period scale with orbit size?

**The fitted period exponent was 1.500007 across 45 orbits.** Kepler’s third law predicts 1.5. The fit uses the semimajor axis measured from the simulated orbit. The requested starting axis is available separately in the table.

The sweep covers eccentricities from 0.15 to 0.70. Compare the energy and area-rate errors at fixed axis as eccentricity increases. The orbit passes periapsis more quickly at higher eccentricity, so a fixed time step resolves that part of the orbit less well. The figure shows an individual trajectory. The exponent uses the full sweep.

![One orbit and its specific energy from the period sweep](periods.svg)

## Data and plots

| Study | Measurements | Figure | Recorded curves |
| --- | --- | --- | --- |
| periods | [CSV](periods.csv) | [SVG](periods.svg) | Available on rerun |

Run from the repository root to regenerate the selected studies and their complete tables.

```sh
./physics run kepler --study periods
```
