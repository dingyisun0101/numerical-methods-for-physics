//! Independent references, limiting regimes and deterministic reproducibility.
use physics_models::*;
use serde_json::json;

fn check_single(data: &Data) -> Result<()> {
    data.validate()?;
    // A widened report must represent actual single-precision measurements.
    for value in data
        .values
        .values()
        .copied()
        .chain(data.curves.values().flatten().flat_map(|&(x, y)| [x, y]))
    {
        assert_eq!(value, f64::from(value as f32));
    }
    Ok(())
}

/// These models only suspend at completed, immediately resumable blocks.
fn finish<F: std::future::Future>(work: F) -> F::Output {
    use std::task::{Context, Poll, Waker};
    let mut work = std::pin::pin!(work);
    loop {
        if let Poll::Ready(data) = work.as_mut().poll(&mut Context::from_waker(Waker::noop())) {
            return data;
        }
    }
}

macro_rules! trial {
    (async $module:ident,$settings:expr) => {{
        let p: $module::Settings = serde_json::from_value($settings)?;
        p.validate()?;
        let single = Execution::standalone(Precision::Single)?;
        check_single(&finish($module::solve(&p, 342_109, &single, async || {}))?)?;
        let row = finish($module::solve(
            &p,
            342_109,
            &Execution::standalone(Precision::Double)?,
            async || {},
        ))?;
        row.validate()?;
        row
    }};
    ($module:ident,$settings:expr) => {{
        let p: $module::Settings = serde_json::from_value($settings)?;
        p.validate()?;
        let single = Execution::standalone(Precision::Single)?;
        check_single(&$module::solve(&p, 342_109, &single)?)?;
        let row = $module::solve(&p, 342_109, &Execution::standalone(Precision::Double)?)?;
        row.validate()?;
        row
    }};
}

#[test]
fn dispersion_and_group_velocity() -> Result<()> {
    let d = trial!(async coupled_chain,
        json!({"n":16,"step":0.1,"steps":480,"stride":2})
    );
    let batch = trial!(async coupled_chain,
        json!({"n":16,"step":0.1,"steps":480,"stride":2,"translated_pulses":true})
    );
    assert_eq!(batch["pulse_origins"], 16.);
    assert!(batch["translation_error"] < 1e-11);
    assert!((batch["sound_speed"] - d["sound_speed"]).abs() < 1e-12);
    for (p, q) in d.curves["dispersion"].iter().zip(&d.curves["analytic"]) {
        assert!((p.1 - q.1).abs() < 0.004 * q.1);
    }
    assert!((d["group_velocity"] - 0.5f64.sqrt()).abs() < 0.06);
    Ok(())
}

#[test]
fn alternating_and_pulse_limits() -> Result<()> {
    for (ratio, expected) in [(0.45, -0.8), (0.55, -1.2)] {
        let d = trial!(
            heat_equation,
            json!({"n":32,"length":16.,"ratio":ratio,"mode":{"mode":16},"steps":16,"method":"forward"})
        );
        assert!(d["field_error"] < 1e-10);
        assert!((d["one_step"] - expected).abs() < 1e-12);
    }
    let d = trial!(
        heat_equation,
        json!({"n":64,"length":16.,"ratio":0.2,"mode":{"profile":"pulse"},"steps":15,"method":"exact"})
    );
    assert!(!d.values.contains_key("expected") && !d.values.contains_key("rate"));
    assert!((d["D"] - 1.).abs() < 1e-8);
    Ok(())
}

#[test]
fn free_packet_phase_and_box_transfer() -> Result<()> {
    let d = trial!(async quantum_tunneling,
        json!({"n":512,"dx":0.5,"k":1.,"sigma":5.,"step":0.05,"steps":40,"height":0.,"width":2.})
    );
    assert!(d["phase_error"] < 1e-10);
    let box_result = trial!(
        quantum_wells,
        json!({"n":31,"length":6.,"height":0.,"width":0.,"steps":1200,"step":0.05})
    );
    assert!(box_result["grid_error"] < 0.0002);
    assert!((box_result["measured_period"] / box_result["predicted_period"] - 1.).abs() < 0.001);
    Ok(())
}

#[test]
fn single_precision_box_modes_match_the_discrete_dirichlet_spectrum() -> Result<()> {
    let ctx = Execution::standalone(Precision::Single)?;
    // Exercise non-binary grid spacings as well as exactly representable ones.
    for n in [31, 63] {
        for length in [6., 7.1, 8., 10., 12.] {
            let settings: quantum_wells::Settings = serde_json::from_value(json!({
                "n":n,"length":length,"height":0.,"width":1.,"step":0.04,"steps":6200
            }))?;
            let data = quantum_wells::solve(&settings, 0, &ctx)?;
            check_single(&data)?;
            let intervals = f64::from(n + 1);
            let dx = length / intervals;
            let modes = &data.curves["energy ladder"];
            assert_eq!(modes.len(), n as usize);
            for &(mode, energy) in &modes[..4] {
                let phase = std::f64::consts::PI * mode / (2. * intervals);
                let exact = 2. * (phase.sin() / dx).powi(2);
                assert!(
                    (energy / exact - 1.).abs() < 32. * f64::from(f32::EPSILON),
                    "n={n}, length={length}, mode={mode}, energy={energy}, exact={exact}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn fine_well_resolves_parity_and_transfer_in_single_precision() -> Result<()> {
    let p: quantum_wells::Settings = serde_json::from_value(json!({
        "n":511, "length":8., "height":1., "width":1., "steps":16000, "step":0.04
    }))?;
    let ctx = Execution::standalone(Precision::Single)?;
    let row = quantum_wells::solve(&p, 0, &ctx)?;
    assert!(row["gap"] > 100. * row["residual"]);
    assert!(row["parity_0"] > 0.99 && row["parity_1"] < -0.99);
    assert!(row["norm_error"] < 0.001);
    assert!((row["measured_period"] / row["predicted_period"] - 1.).abs() < 0.001);
    Ok(())
}

#[test]
fn equilibrium_ensemble_and_reproducibility() -> Result<()> {
    let p = json!({"n":2048,"steps":150,"step":0.1,"gamma":1.,"temperature":1.,"replica":0});
    let d = trial!(async brownian_motion, p.clone());
    let again = trial!(async brownian_motion, p);
    assert_eq!(d.values, again.values);
    assert!((brownian_motion::short_diffusion(&d)? - d["D_gk_short"]).abs() < 1e-12);
    let mut linear = d.clone();
    linear.curves.insert(
        "MSD".into(),
        [(1., 300.), (8., 35.), (9., 39.), (10., 43.)]
            .into_iter()
            .collect(),
    );
    assert_eq!(brownian_motion::late_diffusion(&linear)?, 2.);
    assert!((d["equipartition"] - 1.).abs() < 0.13);
    assert!((d["tau"] - 1.).abs() < 0.2);
    assert!((d["early_power"] - 2.).abs() < 0.2);
    Ok(())
}

#[test]
fn circular_and_eccentric_orbits() -> Result<()> {
    for e in [0., 0.6] {
        let d = trial!(
            kepler,
            json!({"axis":1.,"e":e,"step":0.005,"steps":3000,"method":"verlet"})
        );
        assert!((d["measured_axis"] - 1.).abs() < 0.001);
        assert!(d["reversal_error"] < 1e-8);
        if e == 0. {
            assert!(!d.values.contains_key("period"));
        } else {
            assert!(d["focus_offset"] < 0.001);
            assert!(d["area_rate_error"] < 1e-12);
            assert!((d["period"] - std::f64::consts::TAU).abs() < 0.005);
        }
    }
    Ok(())
}

#[test]
fn exact_ising_high_temperature_limit() -> Result<()> {
    let d = trial!(async ising,
        json!({"n":4,"temperature":1e12,"field":0.,"warmup":0,"sweeps":64,"replica":0,"exact":true})
    );
    assert_eq!(d["checked_energy_levels"], 15.);
    // Independent fair signs give <M^4> = 3 N^2 - 2 N.
    assert!((d["binder"] - 2. / 48.).abs() < 1e-9);
    assert!(d["energy"].abs() < 1e-9);
    Ok(())
}

#[test]
fn discrete_harmonic_convergence() -> Result<()> {
    let mut errors = vec![];
    for n in [16, 32, 64] {
        let d = trial!(
            capacitor,
            json!({"n":n,"side":2.,"gap":0.5,"width":1.,"tolerance":1e-12,"geometry":"smooth"})
        );
        errors.push(d["reference_error"]);
    }
    for w in errors.windows(2) {
        assert!((3.8..4.2).contains(&(w[0] / w[1])));
    }
    Ok(())
}

#[test]
fn fluid_momentum_energy_and_origin() -> Result<()> {
    let d = trial!(async lennard_jones,
        json!({"cells":3,"density":0.4,"temperature":0.9,"cutoff":1.9,"warmup":40,"steps":220,"step":0.002,"replica":0})
    );
    assert!(d["momentum"] < 1e-10 && d["energy_max_drift_per_particle"] < 0.005);
    assert_eq!(d.curves["MSD"][0], (0., 0.));
    assert!(d.curves["VACF"][0].1 > 0.);
    Ok(())
}

#[test]
fn periodic_barrier_has_second_order_phase_accuracy() -> Result<()> {
    let mut errors = vec![];
    for steps in [240, 480] {
        let d = trial!(async quantum_tunneling,
            json!({"n":128,"dx":1.5,"k":0.85,"sigma":6.,"step":60./steps as f64,"steps":steps,"height":0.5,"width":3.})
        );
        errors.push(d["eigenmode_error"]);
    }
    assert!((3.8..4.2).contains(&(errors[0] / errors[1])), "{errors:?}");
    Ok(())
}

/// An artificial size series with deliberately non-Ising exponents. No exact
/// critical value should enter a fit, even when jackknife resampling is enabled.
#[test]
fn scaling_recovers_unconstrained_exponents() -> Result<()> {
    Execution::standalone(Precision::Double)?;
    let mut rows = vec![];
    let (tc, nu, beta, gamma) = (2.37, 1.25, 0.21, 1.43);
    for l in [6_f64, 8., 12., 16., 24.] {
        for t in [2.2, 2.35, 2.4, 2.5] {
            for rep in 0..4 {
                let mut row = Data::default();
                let x = l.powf(1. / nu);
                for (key, value) in [
                    ("field", 0.),
                    ("size", l),
                    ("replica", rep as f64),
                    ("T", t),
                    ("binder", 0.6 - 0.1 * (t - tc) * x),
                    ("binder_derivative", -0.1 * x),
                    ("abs_m", l.powf(-beta / nu)),
                    ("chi_abs", l.powf(gamma / nu)),
                    ("eta", 0.31),
                    ("heat", l.ln()),
                    ("tau_E", l),
                    ("tau_m", l * l),
                ] {
                    row.values.insert(key.into(), value);
                }
                rows.push(row);
            }
        }
    }
    let (fits, panels) = ising::analyze(&rows)?;
    for (key, expected) in [
        ("Tc", tc),
        ("nu", nu),
        ("beta", beta),
        ("gamma", gamma),
        ("eta", 0.31),
        ("dynamic_z_m", 2.),
    ] {
        assert!((fits[key].as_f64().unwrap() - expected).abs() < 1e-10);
    }
    assert_eq!(panels[0].3.len(), 5);
    assert_eq!(fits["valid_jackknife_crossings"], 4);
    // Reversing the ordering of the curves eliminates the specified crossing.
    for row in &mut rows {
        *row.values.get_mut("binder").unwrap() *= -1.;
    }
    let (invalid, _) = ising::analyze(&rows)?;
    assert!(invalid.get("Tc").is_none());
    Ok(())
}

#[test]
fn field_estimator_pairs_opposite_signs() -> Result<()> {
    Execution::standalone(Precision::Double)?;
    let mut rows = vec![];
    for h in [-0.2_f64, -0.1, -0.05, 0.05, 0.1, 0.2] {
        let mut row = Data::default();
        for (key, value) in [
            ("field", h),
            ("size", 24.),
            ("T", 2.34),
            ("signed_m", 0.02 + h.signum() * h.abs().powf(1. / 9.)),
        ] {
            row.values.insert(key.into(), value);
        }
        for name in ["magnetization", "histogram"] {
            row.curves
                .insert(name.into(), [(0., 1.)].into_iter().collect());
        }
        rows.push(row);
    }
    let (fits, _) = ising::analyze(&rows)?;
    let fit = &fits["bracketed_field_fits"][0];
    assert!((fit["delta"].as_f64().unwrap() - 9.).abs() < 1e-10);
    assert!((fit["reversal_sum"][0][1].as_f64().unwrap() - 0.04).abs() < 1e-10);
    Ok(())
}

#[test]
fn sampled_ising_matches_small_lattice_boltzmann_sum() -> Result<()> {
    let settings = |exact| json!({"n":4,"temperature":2.27,"field":0.,"warmup":500,"sweeps":16000,"replica":1,"exact":exact});
    let truth = trial!(async ising, settings(true));
    let sampled = trial!(async ising, settings(false));
    for key in ["energy", "abs_m", "binder"] {
        assert!((sampled[key] - truth[key]).abs() < 0.035, "{key}");
    }
    Ok(())
}

#[test]
fn dropping_a_suspended_ensemble_preserves_the_seeded_result() -> Result<()> {
    use std::task::{Context, Waker};
    let p: brownian_motion::Settings = serde_json::from_value(json!({
        "n": 256, "steps": 150, "step": 0.1, "gamma": 1., "temperature": 1., "replica": 0
    }))?;
    p.validate()?;
    let ctx = Execution::standalone(Precision::Double)?;
    let solve = || brownian_motion::solve(&p, 123, &ctx, async || {});
    let reference = finish(solve())?;
    {
        let mut work = std::pin::pin!(brownian_motion::solve(
            &p,
            123,
            &ctx,
            std::future::pending::<()>
        ));
        let mut cx = Context::from_waker(Waker::noop());
        for _ in 0..2 {
            assert!(work.as_mut().poll(&mut cx).is_pending());
        }
    }
    let repeated = finish(solve())?;
    assert_eq!(repeated.values, reference.values);
    assert_eq!(repeated.curves, reference.curves);
    Ok(())
}

#[test]
fn resolution_changes_do_not_create_scaling_experiments() -> Result<()> {
    Execution::standalone(Precision::Double)?;
    let rows: Vec<_> = (0..24)
        .map(|i| {
            let mut row = Data::default();
            row.values.extend([
                ("q".into(), 0.3),
                ("rate".into(), 0.09 + i as f64 * 1e-6),
                ("D".into(), 1.),
                ("axis".into(), 1.),
                ("measured_axis".into(), 1. + i as f64 * 1e-6),
                ("period".into(), 6. + i as f64 * 1e-5),
            ]);
            row.flags.insert("verlet".into(), true);
            for curve in ["temperature step 0", "signal", "orbit", "specific energy"] {
                row.curves
                    .insert(curve.into(), [(0., 0.)].into_iter().collect());
            }
            row
        })
        .collect();
    for name in [
        heat_equation::Comparison::Profile,
        heat_equation::Comparison::ModeScan,
    ] {
        let (estimates, _) = heat_equation::analyze(&rows, name)?;
        assert!(estimates["dynamic_exponent"].is_null());
        assert!(estimates["low_q_exponent"].is_null());
    }
    for name in [false, true] {
        let (estimates, _) = kepler::analyze(&rows, name)?;
        assert!(estimates["period_axis_exponent"].is_null());
    }
    Ok(())
}

#[test]
fn singular_or_undefined_inputs_are_reported() -> Result<()> {
    let uniform: heat_equation::Settings = serde_json::from_value(json!({
        "n":64,"length":16.,"ratio":0.2,"mode":{"mode":0},"steps":15,"method":"exact"
    }))?;
    assert!(uniform.validate().is_err());
    let single = Execution::standalone(Precision::Single)?;
    let orbit: kepler::Settings = serde_json::from_value(json!({
        "axis":1.,"e":0.99999999999,"step":0.01,"steps":300,"method":"verlet"
    }))?;
    orbit.validate()?;
    let error = kepler::solve(&orbit, 0, &single).unwrap_err();
    assert!(error.to_string().contains("periapsis"));
    Ok(())
}

#[test]
fn saturated_spins_have_no_measurable_correlation_time() -> Result<()> {
    let d = trial!(async ising,json!({
        "n":4,"temperature":0.001,"field":0.,"warmup":0,"sweeps":64,
        "exact":false,"replica":0
    }));
    assert_eq!(d["abs_m"], 1.);
    assert_eq!(d.counts["size"], 4);
    for key in ["tau_m", "tau_E", "effective_m"] {
        assert!(!d.values.contains_key(key));
        assert!(d.unresolved.contains_key(key));
    }
    Ok(())
}
