//! One admitted Workflow context per workload. Managed runs and their
//! observations share the grant, including during checkpoint replay.
use physics_models::execution::{Evolution, Executor};
use scientific_workflow::{
    ComputeRequirement, InitializationContext, UnitResult,
    staged::{
        Context, ManagedRun, Prepared,
        compute::{Device, Inputs, Program, Run},
    },
};
use serde::{Deserialize, Serialize};
use std::{cell::RefCell, rc::Rc};

pub(crate) const REQUIREMENT: ComputeRequirement = if cfg!(feature = "cuda") {
    ComputeRequirement::BackendManaged
} else {
    ComputeRequirement::BackendManagedNativeCpu
};

/// An initialized device and the device selected for evolution are independent facts.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Usage {
    pub cuda_build: bool,
    pub threads: usize,
    pub mode: String,
    pub preference: scientific_workflow::Placement,
    pub device: Option<String>,
    pub fallback: Option<String>,
    pub provider: String,
    pub placement: String,
    pub confirmed_steps: u64,
    pub gpu_steps: u64,
}

#[cfg(feature = "cuda")]
fn device() -> UnitResult<String> {
    // SAFETY: cudarc probes the platform CUDA driver, with no user-supplied symbols.
    if !unsafe { cudarc::driver::sys::is_culib_present() } {
        return Err("CUDA driver unavailable".into());
    }
    let gpu = cudarc::driver::CudaContext::new(0)?;
    Ok(format!("cuda:0 {}", gpu.name()?))
}

pub(crate) fn devices() -> UnitResult<()> {
    println!("CPU capacity = {}", std::thread::available_parallelism()?);
    #[cfg(feature = "cuda")]
    println!("CUDA device = {}", device()?);
    Ok(())
}

pub(crate) struct Admission {
    context: Context,
    usage: Rc<RefCell<Usage>>,
}

pub(crate) fn admit(init: &InitializationContext) -> UnitResult<Admission> {
    let usage = Usage {
        cuda_build: cfg!(feature = "cuda"),
        threads: init.cpu_allocation().ok_or("missing CPU grant")?.capacity(),
        preference: init.placement(),
        mode: "Cpu".into(),
        device: None,
        fallback: None,
        placement: "cpu".into(),
        provider: "native".into(),
        confirmed_steps: 0,
        gpu_steps: 0,
    };
    #[cfg(feature = "cuda")]
    let mut usage = usage;
    #[cfg(feature = "cuda")]
    let context = if let Some(grant) = init.gpu_allocation() {
        usage.mode = "Mixed".into();
        match device() {
            Ok(id) => {
                // No benchmark claim. Equal costs leave the choice to the task's
                // declared preference and the available resident implementations.
                let cost = scientific_workflow::staged::compute::Projection {
                    cpu_ps: 1,
                    gpu_ps: 1,
                    cpu_fixed_ns: 0,
                    gpu_fixed_ns: 0,
                };
                let context = Context::with_gpu(init, &id, cost)?;
                usage.device = Some(id);
                context
            }
            Err(e) => {
                if matches!(
                    grant.options(),
                    scientific_workflow::BackendOptions::Mixed {
                        require_gpu: true,
                        ..
                    }
                ) {
                    return Err(e);
                }
                usage.fallback = Some(e.to_string());
                Context::new(init)?
            }
        }
    } else {
        Context::new(init)?
    };
    #[cfg(not(feature = "cuda"))]
    let context = Context::new(init)?;
    Ok(Admission {
        context,
        usage: Rc::new(RefCell::new(usage)),
    })
}

impl Admission {
    pub(crate) fn prepare(&self, program: &Program) -> UnitResult<Prepared> {
        let prepared = self.context.prepare(program)?;
        let plan = prepared.plan();
        let mut usage = self.usage.borrow_mut();
        usage.provider = plan.provider().into();
        let cpu = plan
            .instructions()
            .iter()
            .any(|op| op.device() != Device::Gpu);
        let gpu = plan
            .instructions()
            .iter()
            .any(|op| op.device() != Device::Cpu);
        usage.placement = match (cpu, gpu) {
            (true, true) => "mixed",
            (false, true) => "gpu",
            _ => "cpu",
        }
        .into();
        if !gpu
            && usage.device.is_some()
            && usage.preference
                == scientific_workflow::Placement::Prefer(scientific_workflow::Device::Gpu)
        {
            usage.fallback = Some(format!("CPU plan selected: {:?}", plan.fallbacks()));
        }
        Ok(prepared)
    }
    pub(crate) fn usage(&self) -> Usage {
        self.usage.borrow().clone()
    }
}
struct Managed {
    run: ManagedRun,
    usage: Rc<RefCell<Usage>>,
}
impl Executor for Admission {
    fn start(&self, program: &Program, inputs: &Inputs) -> UnitResult<Box<dyn Evolution>> {
        let run = self.prepare(program)?.start(inputs)?;
        Ok(Box::new(Managed {
            run,
            usage: self.usage.clone(),
        }))
    }
}
impl Evolution for Managed {
    fn state(&self) -> &Run {
        self.run.run()
    }
    fn advance(&mut self, steps: u64) -> UnitResult {
        self.run.execute_steps(steps)?;
        let mut usage = self.usage.borrow_mut();
        usage.confirmed_steps += steps;
        if usage.placement != "cpu" {
            usage.gpu_steps += steps;
        }
        Ok(())
    }
}
