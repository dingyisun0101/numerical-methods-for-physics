//! How oscillator observables map to the common plotting primitives.
use crate::{
    plot::{self, Curve, Panel, Points},
    report::{METHODS, Row, Study, group},
};
use harmonic_oscillator::{Method, Result};

fn line(method: Method, points: Points, markers: bool) -> Curve {
    let (label, color) = match method {
        Method::Forward => ("Forward Euler", "#bd4d23"),
        Method::Symplectic => ("Symplectic Euler", "#00776f"),
    };
    Curve {
        label: label.into(),
        color,
        points,
        markers,
    }
}

fn exact(points: Points) -> Curve {
    Curve {
        label: "Exact".into(),
        color: "#424a82",
        points,
        markers: false,
    }
}

fn diagnostic(
    rows: &[Row],
    title: &'static str,
    x: &'static str,
    y: &'static str,
    project: fn(&Row) -> (f64, f64),
) -> Panel {
    let lines = METHODS
        .into_iter()
        .map(|method| {
            let points = group(rows, method).into_iter().map(project).collect();
            line(method, points, true)
        })
        .collect();
    Panel {
        title,
        x,
        y,
        lines,
        guide: None,
        equal_scale: false,
    }
}

pub fn oscillator(study: Study, rows: &[Row]) -> Result<String> {
    match study {
        Study::Phase => {
            let first = &rows[0];
            let p = first.parameters();
            let mut phase = Panel {
                title: "Orbit in phase space",
                x: "Displacement  q",
                y: "Velocity  v",
                lines: vec![],
                guide: None,
                equal_scale: true,
            };
            let mut energy = Panel {
                title: "Energy through time",
                x: "Time  t",
                y: "Energy ratio  E / E₀",
                lines: vec![],
                guide: None,
                equal_scale: false,
            };
            for method in METHODS {
                let row = group(rows, method)[0];
                phase.lines.push(line(
                    method,
                    row.selected().iter().map(|s| (s.q, s.v)).collect(),
                    false,
                ));
                energy.lines.push(line(
                    method,
                    row.selected()
                        .iter()
                        .map(|s| (s.time, s.energy / row.samples[0].energy))
                        .collect(),
                    false,
                ));
            }
            phase.lines.push(exact(
                first.selected().iter().map(|s| p.exact(s.time)).collect(),
            ));
            energy
                .lines
                .push(exact(vec![(0., 1.), (first.metrics.end_time, 1.)]));
            plot::figure(
                "Does the integrator conserve the orbit?",
                &format!(
                    "Harmonic oscillator    /    m = {}    k = {}    A = {}    h = {}    /    dimensionless",
                    p.mass, p.stiffness, p.amplitude, p.step
                ),
                [phase, energy],
            )
        }
        Study::Convergence => plot::figure(
            "Accuracy under step refinement",
            &format!(
                "Matched time t = {}    /    velocity scaled by 1/ω    /    dimensionless",
                rows[0].metrics.end_time
            ),
            [
                diagnostic(
                    rows,
                    "Joint state error",
                    "log₁₀ h",
                    "log₁₀ error",
                    |r| (r.parameters().step.log10(), r.metrics.joint_error.log10()),
                ),
                diagnostic(
                    rows,
                    "Energy variation",
                    "Step size  h",
                    "Range of E / E₀",
                    |r| {
                        (
                            r.parameters().step,
                            r.metrics.max_energy_ratio - r.metrics.min_energy_ratio,
                        )
                    },
                ),
            ],
        ),
        Study::Stability => {
            let mut full = diagnostic(
                rows,
                "Growth across the scan",
                "Dimensionless step  hω",
                "log₁₀ peak E / E₀",
                |r| {
                    (
                        r.parameters().step * r.parameters().omega(),
                        r.metrics.max_energy_ratio.log10(),
                    )
                },
            );
            full.guide = Some(2.);
            let mut detail = Panel {
                title: "Near the stability boundary",
                x: full.x,
                y: full.y,
                lines: vec![],
                guide: full.guide,
                equal_scale: false,
            };
            for curve in &full.lines {
                detail.lines.push(Curve {
                    label: curve.label.clone(),
                    color: curve.color,
                    markers: true,
                    points: curve
                        .points
                        .iter()
                        .copied()
                        .filter(|(x, _)| (1.89..=2.11).contains(x))
                        .collect(),
                });
            }
            plot::figure(
                "A finite window on instability",
                &format!(
                    "{} steps per trajectory    /    dashed line at the symplectic Euler boundary hω = 2",
                    rows[0].metrics.transitions
                ),
                [full, detail],
            )
        }
        Study::PeriodLaw => {
            let slice = |vary_mass: bool| -> Result<Panel> {
                let (title, x) = if vary_mass {
                    ("Change mass at k = 1", "Mass  m")
                } else {
                    ("Change stiffness at m = 1", "Stiffness  k")
                };
                let mut panel = Panel {
                    title,
                    x,
                    y: "Measured period  P",
                    lines: vec![],
                    guide: None,
                    equal_scale: false,
                };
                let mut reference = Vec::new();
                for method in METHODS {
                    let series = group(rows, method);
                    let step = series[0].parameters().step;
                    let mut points = Vec::new();
                    for row in series {
                        let p = row.parameters();
                        let (a, b) = if vary_mass {
                            (p.mass, p.stiffness)
                        } else {
                            (p.stiffness, p.mass)
                        };
                        if p.step == step && b == 1. {
                            points.push((a, row.metrics.period.ok_or("no period")?));
                            if method == Method::Forward {
                                reference.push((a, row.metrics.reference_period))
                            }
                        }
                    }
                    points.sort_by(|a, b| a.0.total_cmp(&b.0));
                    panel.lines.push(line(method, points, true));
                }
                reference.sort_by(|a, b| a.0.total_cmp(&b.0));
                panel.lines.insert(0, exact(reference));
                Ok(panel)
            };
            plot::figure(
                "Measuring the spring period",
                "Fine-step slices of the two-variable fit    /    curves can overlap at this scale    /    dimensionless",
                [slice(true)?, slice(false)?],
            )
        }
    }
}
