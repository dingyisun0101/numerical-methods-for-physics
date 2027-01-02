//! Estimates from observed states. Only the error diagnostics use the analytic solution.
use crate::{Method, Parameters, Reporting, Result, Sample};
use physics_numerics::{Precision, statistics};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
type Samples<T> = Vec<T>;
type Series<T> = Vec<(T, T)>;
use std::f64::consts::TAU;

/// Diagnostics through the selected common physical time, inclusive.
#[derive(Clone, Debug, Serialize)]
pub struct Metrics {
    pub end_time: Reporting,
    pub transitions: usize,
    pub min_energy_ratio: Reporting,
    pub max_energy_ratio: Reporting,
    pub joint_error: Reporting,
    /// Unwrapped phase relative to the exact solution. Undefined for stability scans at or above 2.
    pub phase_drift_rad: Option<Reporting>,
    pub complete_cycles: usize,
    /// Time between successive downward crossings, averaged over all complete cycles.
    pub period: Option<Reporting>,
    pub reference_period: Reporting,
}

pub fn measure(p: Parameters, series: &[Sample], at_time: Option<Reporting>) -> Result<Metrics> {
    measure_recorded(p, series, at_time, Precision::Double)
}

/// Check the initial displacement in the representation of the recorded state.
pub fn measure_recorded(
    p: Parameters,
    series: &[Sample],
    at_time: Option<Reporting>,
    precision: Precision,
) -> Result<Metrics> {
    p.validate()?;
    let origin = match p.equation {
        crate::Equation::Anchored { rest_length } => rest_length,
        crate::Equation::Displacement => 0.,
    };
    let expected = match precision {
        Precision::Single => ((origin as f32 + p.amplitude as f32) - origin as f32) as f64,
        Precision::Double => (origin + p.amplitude) - origin,
    };
    let Some(first) = series.first() else {
        return Err("empty trajectory".into());
    };
    let end_time = at_time.unwrap_or(series.last().unwrap().time);
    let n = (end_time / p.step).round() as usize;
    let close = |a: Reporting, b: Reporting| {
        (a - b).abs() <= 64. * Reporting::EPSILON * a.abs().max(b.abs())
    };
    if !end_time.is_finite() || n == 0 || n >= series.len() || !close(series[n].time, end_time) {
        return Err("requested time is absent from trajectory".into());
    }
    if !close(first.q, expected) || first.v != 0. || first.energy <= 0. {
        return Err("wrong initial conditions".into());
    }
    let omega = p.omega();
    let (mut low, mut high): (Reporting, Reporting) = (1.0, 1.0);
    let mut phase = 0.;
    let mut crossings = Samples::new();
    for (i, s) in series[..=n].iter().enumerate() {
        if ![s.time, s.q, s.v, s.energy].iter().all(|v| v.is_finite())
            || !close(s.time, i as Reporting * p.step)
            || !close(s.energy, p.energy(s.q, s.v))
        {
            return Err(format!("invalid sample or cadence at iteration {i}").into());
        }
        let ratio = s.energy / first.energy;
        if !ratio.is_finite() {
            return Err("energy ratio overflow".into());
        }
        low = low.min(ratio);
        high = high.max(ratio);
        if i == 0 {
            continue;
        }
        let prev = series[i - 1];
        if prev.q > 0. && s.q <= 0. {
            crossings.push(prev.time + (s.time - prev.time) * prev.q / (prev.q - s.q));
        }
        let angle = |x: &Sample| (-x.v / omega).atan2(x.q);
        let delta = angle(s) - angle(&prev);
        phase += delta.sin().atan2(delta.cos());
    }
    let complete_cycles = crossings.len().saturating_sub(1);
    let period = (complete_cycles > 0)
        .then(|| (crossings[complete_cycles] - crossings[0]) / complete_cycles as Reporting);
    let (q, v) = p.exact(end_time);
    let end = series[n];
    Ok(Metrics {
        end_time,
        transitions: n,
        min_energy_ratio: low,
        max_energy_ratio: high,
        joint_error: (end.q - q).hypot((end.v - v) / omega),
        phase_drift_rad: (p.step * omega < 2.).then_some(phase - omega * end_time),
        complete_cycles,
        period,
        reference_period: TAU / omega,
    })
}

/// Ordinary least squares in log space for a one- or two-variable power law.
#[derive(Clone, Debug, Serialize)]
pub struct Fit {
    pub count: usize,
    pub prefactor: Reporting,
    pub first_exponent: Reporting,
    pub second_exponent: Option<Reporting>,
    pub rms_log_residual: Reporting,
    pub max_abs_log_residual: Reporting,
}
/// Independent scales and the measured period in consistent units.
pub struct PeriodMeasurement {
    pub mass: Reporting,
    pub stiffness: Reporting,
    pub period: Reporting,
}
/// Estimate both exponents simultaneously from the centered covariance matrix.
pub fn period_law(rows: &Samples<PeriodMeasurement>) -> Result<Fit> {
    let count = rows.len();
    if count < 4
        || rows.iter().any(|r| {
            [r.mass, r.stiffness, r.period]
                .iter()
                .any(|&v| v <= 0. || !v.is_finite())
        })
    {
        return Err("insufficient positive finite measurements for a fit".into());
    }
    let centered = |value: fn(&PeriodMeasurement) -> Reporting| -> Result<_> {
        let logs: Vec<_> = rows.iter().map(|r| value(r).ln()).collect();
        let mean = statistics::mean(&logs).ok_or("undefined log mean")?;
        Ok((mean, logs.into_iter().map(|v| v - mean).collect::<Vec<_>>()))
    };
    let (mass, x) = centered(|r| r.mass)?;
    let (stiffness, y) = centered(|r| r.stiffness)?;
    let (period, z) = centered(|r| r.period)?;
    let dot =
        |a: &[Reporting], b: &[Reporting]| a.iter().zip(b).map(|(x, y)| x * y).sum::<Reporting>();
    let (xx, xy, yy, xz, yz) = (
        dot(&x, &x),
        dot(&x, &y),
        dot(&y, &y),
        dot(&x, &z),
        dot(&y, &z),
    );
    let det = xx * yy - xy * xy;
    if det <= 64. * Reporting::EPSILON * xx * yy {
        return Err("mass and stiffness must vary independently".into());
    }
    let p = (xz * yy - yz * xy) / det;
    let s = (yz * xx - xz * xy) / det;
    let prefactor = (period - p * mass - s * stiffness).exp();
    let residuals: Vec<_> = (0..count)
        .map(|i| (z[i] - p * x[i] - s * y[i]).abs())
        .collect();
    let rms = (dot(&residuals, &residuals) / count as Reporting).sqrt();
    if ![p, s, prefactor, rms].iter().all(|v| v.is_finite()) {
        return Err("non-finite fit".into());
    }
    Ok(Fit {
        count,
        prefactor,
        first_exponent: p,
        second_exponent: Some(s),
        rms_log_residual: rms,
        max_abs_log_residual: residuals.iter().copied().fold(0., Reporting::max),
    })
}

/// Fit joint final error against time step at a common physical time.
pub fn convergence(rows: &Series<Reporting>) -> Result<Fit> {
    if rows.len() < 3 {
        return Err("refinement needs three or more steps".into());
    }
    let fit = statistics::power_fit(rows.iter().copied())?;
    let maximum = rows
        .iter()
        .map(|(h, e)| (e.ln() - fit.intercept - fit.slope * h.ln()).abs())
        .fold(0., Reporting::max);
    let prefactor = fit.intercept.exp();
    if !prefactor.is_finite() {
        return Err("non-finite coefficient".into());
    }
    Ok(Fit {
        count: fit.count,
        prefactor,
        first_exponent: fit.slope,
        second_exponent: None,
        rms_log_residual: fit.rms,
        max_abs_log_residual: maximum,
    })
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum Study {
    Phase,
    Convergence,
    Stability,
    PeriodLaw,
}
pub const METHODS: [Method; 2] = [Method::Forward, Method::Symplectic];

/// One trajectory's scientific inputs and diagnostics, independent of storage.
pub struct Observation {
    pub parameters: Parameters,
    pub metrics: Metrics,
}

/// Verify matched controls before comparing both integration methods.
pub fn fits(study: Study, rows: &[Observation]) -> Result<Vec<Value>> {
    // The refinement comparison and method comparison need matched designs.
    for row in rows {
        let p = row.parameters;
        for method in METHODS {
            let identical = rows.iter().filter(|other| {
                other.parameters == Parameters { method, ..p }
                    && other.metrics.transitions == row.metrics.transitions
            });
            if identical.count() != 1 {
                return Err("missing or duplicated trajectory in method comparison".into());
            }
        }
        if study == Study::PeriodLaw
            && rows
                .iter()
                .filter(|other| {
                    let q = other.parameters;
                    q.step != p.step && q == Parameters { step: q.step, ..p }
                })
                .count()
                != 1
        {
            return Err("period refinement requires a matched mass and stiffness grid".into());
        }
    }
    let mut output = Vec::new();
    for method in METHODS {
        let mut selected: Vec<_> = rows
            .iter()
            .filter(|r| r.parameters.method == method)
            .collect();
        selected.sort_by(|a, b| a.parameters.step.total_cmp(&b.parameters.step));
        let first = selected
            .first()
            .ok_or("both Euler variants are required")?
            .parameters;
        if selected.iter().any(|row| {
            let p = row.parameters;
            p.equation != first.equation
                || p.amplitude != first.amplitude
                || (study != Study::PeriodLaw
                    && (p.mass != first.mass || p.stiffness != first.stiffness))
        }) {
            return Err("inconsistent controls within a comparison".into());
        }
        match study {
            Study::Phase if selected.len() != 1 => {
                return Err("phase needs one trajectory per method".into());
            }
            Study::Convergence => {
                let data: Series<_> = selected
                    .iter()
                    .map(|r| (r.parameters.step, r.metrics.joint_error))
                    .collect();
                let fit = convergence(&data)?;
                let pair_orders: Samples<_> = data
                    .windows(2)
                    .map(|w| (w[1].1 / w[0].1).ln() / (w[1].0 / w[0].0).ln())
                    .collect();
                if pair_orders.iter().any(|v| !v.is_finite()) {
                    return Err("invalid refinement ratio".into());
                }
                output.push(
                    json!({"method":method,"order":fit.first_exponent,"reference_order":1.,
                    "pair_orders_fine_to_coarse":pair_orders,"fit":fit}),
                );
            }
            Study::PeriodLaw => {
                let mut steps: Samples<_> = selected.iter().map(|r| r.parameters.step).collect();
                steps.dedup();
                if steps.len() != 2 {
                    return Err("the period comparison requires two step sizes".into());
                }
                let mut fine = None;
                for step in steps {
                    let mut data = Samples::new();
                    for row in selected.iter().filter(|r| r.parameters.step == step) {
                        if row.metrics.complete_cycles < 2 {
                            return Err(
                                "period fit needs at least two complete cycles per orbit".into()
                            );
                        }
                        let p = row.parameters;
                        data.push(PeriodMeasurement {
                            mass: p.mass,
                            stiffness: p.stiffness,
                            period: row.metrics.period.ok_or("missing period")?,
                        });
                    }
                    let fit = period_law(&data)?;
                    let (p, s) = (
                        fit.first_exponent,
                        fit.second_exponent.ok_or("missing stiffness exponent")?,
                    );
                    let delta = fine
                        .map(|(a, b): (Reporting, Reporting)| json!({"mass":a-p,"stiffness":b-s}));
                    output.push(json!({"method":method,"step":step,"mass_exponent":p,"stiffness_exponent":s,
                        "reference":{"mass":0.5,"stiffness":-0.5},"fine_minus_coarse":delta,"fit":fit}));
                    fine = Some((p, s));
                }
            }
            _ => {}
        }
    }
    Ok(output)
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Equation, Method};

    #[test]
    fn estimates_unconstrained_powers_and_rejects_degenerate_designs() -> Result<()> {
        wishbone::prelude::Runtime::DEFAULT.start()?;
        let mut rows = Samples::new();
        for m in [0.25_f64, 1., 4.] {
            for k in [0.5_f64, 2.] {
                rows.push(PeriodMeasurement {
                    mass: m,
                    stiffness: k,
                    period: 3.7 * m.powf(-0.37) * k.powf(1.42),
                });
            }
        }
        let fit = period_law(&rows)?;
        assert!((fit.prefactor - 3.7).abs() < 1e-12 && (fit.first_exponent + 0.37).abs() < 1e-12);
        assert!(
            (fit.second_exponent.unwrap() - 1.42).abs() < 1e-12 && fit.rms_log_residual < 1e-12
        );
        assert!(
            period_law(
                &[1., 2., 3., 4.]
                    .into_iter()
                    .map(|x| PeriodMeasurement {
                        mass: x,
                        stiffness: x,
                        period: x
                    })
                    .collect()
            )
            .is_err()
        );
        assert!(
            (convergence(&[(1., 4.), (0.5, 1.), (0.25, 0.25)].into_iter().collect())?
                .first_exponent
                - 2.)
                .abs()
                < 1e-12
        );
        assert!(convergence(&[(1., 0.); 3].into_iter().collect()).is_err());
        Ok(())
    }

    #[test]
    fn recovers_crossing_interval_and_unwraps_phase() -> Result<()> {
        let p = Parameters {
            mass: 1.,
            stiffness: 4.,
            step: 0.01,
            amplitude: 0.1,
            method: Method::Forward,
            equation: Equation::Displacement,
        };
        // A signal with a frequency deliberately different from the model's reference.
        let mut series: Vec<_> = (0..=2000)
            .map(|i| {
                let time = i as f64 * p.step;
                let angle = 1.7 * time;
                let (q, v) = (0.1 * angle.cos(), -0.2 * angle.sin());
                Sample {
                    time,
                    q,
                    v,
                    energy: p.energy(q, v),
                }
            })
            .collect();
        let m = measure(p, &series, None)?;
        assert!((m.period.unwrap() - TAU / 1.7).abs() < 1e-6);
        assert_eq!(m.complete_cycles, 5);
        assert!((m.phase_drift_rad.unwrap() + 6.).abs() < 1e-10);
        assert_eq!(measure(p, &series, Some(2.))?.period, None);
        assert!(measure(p, &series, Some(0.015)).is_err());
        series.remove(5);
        assert!(measure(p, &series, Some(3.)).is_err());
        Ok(())
    }
}
