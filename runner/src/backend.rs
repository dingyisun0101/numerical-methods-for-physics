//! Bind Workflow's grant to the staged executor. Model libraries own the operations.
pub(crate) use scientific_workflow::staged::ExecutionReport as Usage;
use scientific_workflow::{ComputeRequirement, InitializationContext, UnitResult, staged::Context};

pub(crate) const REQUIREMENT: ComputeRequirement = if cfg!(feature = "cuda") {
    ComputeRequirement::BackendManaged
} else {
    ComputeRequirement::BackendManagedNativeCpu
};

pub(crate) fn devices() -> UnitResult<()> {
    println!("CPU capacity = {}", std::thread::available_parallelism()?);
    #[cfg(feature = "cuda")]
    println!("CUDA device = {}", physics_models::cuda::device()?);
    Ok(())
}

pub(crate) fn admit(init: &InitializationContext) -> UnitResult<Context> {
    if let Some(design) = init.design() {
        design.check_precision(
            init.precision(),
            init.precision(),
            scientific_workflow::Precision::Double,
        )?;
    }
    #[cfg(feature = "cuda")]
    {
        Context::discover(init, physics_models::cuda::device)
    }
    #[cfg(not(feature = "cuda"))]
    {
        Context::new(init)
    }
}
