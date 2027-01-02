//! An independent caller may configure Wishbone before using either width.
use physics_numerics::{Execution, Precision};
use wishbone::runtime::{CPU, RAM, Runtime, bytes, threads};

#[test]
fn existing_process_policy_is_preserved() -> wishbone::Result<()> {
    let rt = Runtime::DEFAULT.limit(RAM, bytes(8192)).start()?;
    // Caller retains allocation authority even after changing the active worker count.
    let ceiling = Runtime::current()?.resources().ceiling;
    rt.resources().resize(CPU, threads(1))?.wait()?;
    for width in [Precision::Double, Precision::Single] {
        let context = Execution::standalone(width)?;
        assert_eq!(context.precision, width);
        assert!(!context.require_gpu);
        let runtime = Runtime::current()?;
        assert_eq!(runtime.statistics().config().memory_budget, 8192);
        assert_eq!(runtime.resources().ceiling, ceiling);
        assert_eq!(runtime.resources().limit, 1);
    }
    Ok(())
}
