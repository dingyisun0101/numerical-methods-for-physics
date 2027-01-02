//! Synthetic observations exercise the report independently of any numerical backend.
use super::*;
use crate::backend::Usage;
use harmonic_oscillator::Equation;

fn synthetic(method: Method, step: f64, mass: f64, stiffness: f64) -> UnitResult<Row> {
    let p = Parameters {
        method,
        step,
        amplitude: 0.1,
        mass,
        stiffness,
        equation: Equation::Displacement,
    };
    static START: std::sync::Once = std::sync::Once::new();
    START.call_once(|| {
        wishbone::prelude::Runtime::DEFAULT.start().unwrap();
    });
    let usage = Usage {
        report: scientific_workflow::WishboneReport {
            precision: scientific_workflow::Precision::Double,
            threads: 1,
            mode: scientific_workflow::WishboneMode::Cpu,
            device: None,
            fallback: None,
            gpu_dispatches: 0,
            gpu_operations: Default::default(),
            host_operations: 0,
            preference: Default::default(),
            placement: None,
            provider: "test".into(),
        },
        required_gpu_steps: false,
        gpu_steps: 0,
        gpu_stage: String::new(),
    };
    let conditions = Conditions {
        design: None,
        parameters: p,
        restart: None,
        usage,
    };
    let samples: Vec<_> = (0..=(30. / step).round() as usize)
        .map(|n| {
            let time = n as f64 * step;
            let (q, v) = p.exact(time);
            Sample {
                time,
                q,
                v,
                energy: p.energy(q, v),
            }
        })
        .collect();
    let metrics = analysis::measure(p, &samples, None)?;
    Ok(Row {
        task: "analytical".into(),
        recorded_iterations: samples.len() as u64 - 1,
        conditions,
        metrics,
        samples,
    })
}

#[test]
fn phase_products_share_the_same_series_index() -> UnitResult {
    let dir = tempfile::tempdir()?;
    let rows = [
        synthetic(Method::Forward, 0.05, 1., 1.)?,
        synthetic(Method::Symplectic, 0.05, 1., 1.)?,
    ];
    publish(dir.path(), Study::Phase, &Value::Null, &rows)?;
    let read = |suffix: &str| fs::read_to_string(dir.path().join(format!("phase-{suffix}")));
    let summary: Value = serde_json::from_str(&read("summary.json")?)?;
    assert_eq!(summary["series"][0]["metrics"]["transitions"], 600);
    assert_eq!(summary["series"][0]["recorded_iterations"], 600);
    assert_eq!(read("metrics.csv")?.lines().count(), 3);
    assert_eq!(read("samples.csv")?.lines().count(), 1203);
    let figure = read("figure.svg")?;
    assert_eq!(figure.matches("<polyline").count(), 6);
    assert!(!figure.contains("NaN"));
    Ok(())
}

#[test]
fn fits_use_matching_complete_grids() -> UnitResult {
    let mut rows = Vec::new();
    for method in METHODS {
        for h in [0.1, 0.05] {
            for m in [1., 1.25] {
                for k in [0.8, 1.] {
                    rows.push(synthetic(method, h, m, k)?);
                }
            }
        }
    }
    let estimates = fits(Study::PeriodLaw, &rows)?;
    assert_eq!(estimates.len(), 4);
    for estimate in &estimates {
        assert!((estimate["mass_exponent"].as_f64().unwrap() - 0.5).abs() < 0.0001);
        assert!((estimate["stiffness_exponent"].as_f64().unwrap() + 0.5).abs() < 0.0001);
    }
    assert!(estimates[1]["fine_minus_coarse"]["mass"].is_number());
    assert!(charts::oscillator(Study::PeriodLaw, &rows)?.contains("Measured period"));
    rows.pop();
    assert!(fits(Study::PeriodLaw, &rows).is_err());
    Ok(())
}

#[test]
fn refinement_and_stability_plots_show_the_selected_diagnostics() -> UnitResult {
    let mut refinement = Vec::new();
    let mut scan = Vec::new();
    for method in METHODS {
        for h in [0.25, 0.125, 0.0625] {
            let mut row = synthetic(method, h, 1., 1.)?;
            // Prescribed first-order error, independent of an integrator.
            row.metrics.joint_error = h * 0.1;
            refinement.push(row);
        }
        for h in [1.9, 2., 2.1] {
            scan.push(synthetic(method, h, 1., 1.)?);
        }
    }
    let estimates = fits(Study::Convergence, &refinement)?;
    assert_eq!(estimates.len(), 2);
    assert!((estimates[0]["order"].as_f64().unwrap() - 1.).abs() < 1e-12);
    assert!(charts::oscillator(Study::Convergence, &refinement)?.contains("Joint state error"));
    assert!(scan[1].metrics.phase_drift_rad.is_none());
    assert_eq!(
        charts::oscillator(Study::Stability, &scan)?
            .matches("stroke-dasharray")
            .count(),
        2
    );
    Ok(())
}
