//! Independent discrete identities and comparison to the continuous initial-value problem.
use harmonic_oscillator::{Equation, Execution, Method, Oscillator, Parameters, Precision, Result};

/// Dimensionless unit scales. An exact binary amplitude isolates arithmetic order.
fn base(method: Method, step: f64) -> Parameters {
    Parameters {
        mass: 1.,
        stiffness: 1.,
        amplitude: 0.125,
        step,
        method,
        equation: Equation::Anchored { rest_length: 1. },
    }
}

#[test]
fn exact_first_kick_and_drift_in_both_geometries() -> Result<()> {
    let ctx = Execution::standalone(Precision::Double)?;
    for (method, q) in [(Method::Forward, 0.125), (Method::Symplectic, 0.109375)] {
        for equation in [
            Equation::Anchored { rest_length: 1. },
            Equation::Displacement,
        ] {
            let p = Parameters {
                mass: 2.,
                stiffness: 4.,
                equation,
                ..base(method, 0.25)
            };
            let mut run = Oscillator::start(p, &ctx)?;
            assert_eq!(run.sample()?.energy, 0.03125);
            run.advance()?;
            let s = run.sample()?;
            assert_eq!((s.time, s.q, s.v), (0.25, q, -0.0625));
            assert_eq!(run.iteration(), 1);
        }
    }
    Ok(())
}

#[test]
fn check_forward_growth_and_symplectic_quadratic_invariant() -> Result<()> {
    let ctx = Execution::standalone(Precision::Double)?;
    for method in [Method::Forward, Method::Symplectic] {
        let p = base(method, 0.025);
        let mut run = Oscillator::start(p, &ctx)?;
        for n in 1..=400 {
            run.advance()?;
            let s = run.sample()?;
            let defect = match method {
                Method::Forward => {
                    2. * s.energy - p.amplitude.powi(2) * (1. + p.step * p.step).powi(n)
                }
                Method::Symplectic => 2. * s.energy - p.step * s.q * s.v - p.amplitude.powi(2),
            };
            // Roundoff allowance grows with the number of elementary updates.
            assert!(defect.abs() < 32. * n as f64 * f64::EPSILON);
        }
    }
    Ok(())
}

#[test]
fn joint_error_is_first_order_at_fixed_time() -> Result<()> {
    let ctx = Execution::standalone(Precision::Double)?;
    for method in [Method::Forward, Method::Symplectic] {
        let mut errors = Vec::new();
        for steps in [80, 160, 320] {
            let p = base(method, 1. / steps as f64);
            let mut run = Oscillator::start(p, &ctx)?;
            for _ in 0..steps {
                run.advance()?;
            }
            let s = run.sample()?;
            errors.push((s.q - 0.125 * 1f64.cos()).hypot(s.v + 0.125 * 1f64.sin()));
        }
        for e in errors.windows(2) {
            assert!((1.95..2.05).contains(&(e[0] / e[1])));
        }
    }
    Ok(())
}

#[test]
fn invalid_scales_and_anchor_crossing_do_not_advance() -> Result<()> {
    let ctx = Execution::standalone(Precision::Double)?;
    let p = base(Method::Forward, 1.);
    for bad in [
        Parameters { mass: 0., ..p },
        Parameters {
            step: f64::NAN,
            ..p
        },
        Parameters {
            stiffness: -1.,
            ..p
        },
        base(Method::Symplectic, 2.),
    ] {
        assert!(bad.validate().is_err());
    }
    let mut run = Oscillator::start(p, &ctx)?;
    for _ in 0..5 {
        run.advance()?;
    }
    assert!(run.advance().is_err());
    assert_eq!(run.iteration(), 5);
    let mut signed = Oscillator::start(
        Parameters {
            equation: Equation::Displacement,
            ..base(Method::Symplectic, 2.1)
        },
        &ctx,
    )?;
    for _ in 0..12 {
        signed.advance()?;
    }
    assert!(signed.sample()?.q.abs() > 10.);
    Ok(())
}

#[test]
fn serialized_restart_matches_continuous_state_and_checks_revision() -> Result<()> {
    let ctx = Execution::standalone(Precision::Double)?;
    for method in [Method::Forward, Method::Symplectic] {
        let p = base(method, 0.05);
        let mut run = Oscillator::start(p, &ctx)?;
        for _ in 0..7 {
            run.advance()?;
        }
        let wire = serde_json::to_vec(&run.checkpoint()?)?;
        let saved: Vec<u8> = serde_json::from_slice(&wire)?;
        assert!(Oscillator::restore(Parameters { step: 0.025, ..p }, &ctx, &saved).is_err());
        let mut restored = Oscillator::restore(p, &ctx, &saved)?;
        for n in 7..=17 {
            assert_eq!(restored.iteration(), n);
            assert_eq!(
                serde_json::to_vec(&run.sample()?)?,
                serde_json::to_vec(&restored.sample()?)?
            );
            run.advance()?;
            restored.advance()?;
        }
    }
    Ok(())
}

#[test]
fn precision_changes_the_update_and_is_part_of_restart_compatibility() -> Result<()> {
    let narrow = Execution::standalone(Precision::Single)?;
    let wide = Execution::standalone(Precision::Double)?;
    let p = base(Method::Symplectic, 0.03);
    let mut single = Oscillator::start(p, &narrow)?;
    let mut double = Oscillator::start(p, &wide)?;
    for _ in 0..17 {
        single.advance()?;
        double.advance()?;
    }
    let a = single.sample()?.q;
    let b = double.sample()?.q;
    assert_ne!(a, b);
    assert!((a - b).abs() < 1e-5);
    let bytes = single.checkpoint()?;
    assert!(Oscillator::restore(p, &wide, &bytes).is_err());
    let restored = Oscillator::restore(p, &narrow, &bytes)?;
    assert_eq!(restored.sample()?.q, a);
    Ok(())
}

#[test]
fn unrepresentable_inputs_are_identified_before_start() -> Result<()> {
    let narrow = Execution::standalone(Precision::Single)?;
    let p = base(Method::Forward, 1e-60);
    p.validate()?;
    let error = Oscillator::start(p, &narrow)
        .err()
        .expect("step underflows");
    assert!(error.to_string().contains("step"));
    Oscillator::start(p, &Execution::standalone(Precision::Double)?)?;
    Ok(())
}
