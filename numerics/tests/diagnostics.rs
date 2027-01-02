//! Optional measurements on short or saturated Ising chains.
use physics_numerics::statistics::{correlation_time, linear_fit, power_fit};
use wishbone::runtime::Runtime;

#[test]
fn unresolved_observables_do_not_register_failed_operations() -> wishbone::Result<()> {
    let runtime = Runtime::DEFAULT.start()?;
    let before = runtime.statistics();
    assert!(power_fit(std::iter::empty::<(f64, f64)>()).is_err());
    assert!(linear_fit(&[(1.0, 2.0)]).is_err());
    assert!(linear_fit(&[(1.0, 2.0), (1.0, 3.0)]).is_err());
    assert_eq!(correlation_time(&[1.0_f32; 64], 16, 6.0), None);
    assert_eq!(correlation_time(&[1.0, 0.0], 1, 6.0), None);
    assert!(
        runtime
            .statistics()
            .since(&before)?
            .operations()
            .next()
            .is_none()
    );
    Ok(())
}
