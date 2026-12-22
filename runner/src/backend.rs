//! Translate Workflow admission into one shared execution context per task.
use scientific_workflow::{
    BackendEnvironment, BackendOptions, ComputeRequirement, CpuAllocation, GpuAllocation,
    InitializationContext, UnitResult,
};
use serde::{Deserialize, Serialize};
use staged_physics::math::execution::{
    CpuResources, ExecutionContext, ExecutionMode, ExecutionReport, ResourceLease,
};
use std::sync::Arc;

/// Mixed-capable runtimes need exclusive admission before device discovery.
pub(crate) const REQUIREMENT: ComputeRequirement = if cfg!(feature = "cuda") {
    ComputeRequirement::BackendManaged
} else {
    ComputeRequirement::BackendManagedNativeCpu
};

/// Context and its descendants keep the admitted resource tokens alive.
struct Lease {
    /// CPU grant, including the calling thread.
    _cpu: CpuAllocation,
    /// Optional accelerator envelope.
    _gpu: Option<GpuAllocation>,
}
impl ResourceLease for Lease {}

/// Use only the resources granted for this initialization, never a second thread pool.
pub(crate) fn admit(init: &InitializationContext) -> UnitResult<ExecutionContext> {
    let cpu = init.cpu_allocation().ok_or("missing CPU grant")?.clone();
    let gpu = init.gpu_allocation().cloned();
    let options = gpu
        .as_ref()
        .map(|g| g.options().clone())
        .unwrap_or_default();
    let resources = if cfg!(feature = "cuda") {
        CpuResources::exclusive(cpu.capacity())?
    } else {
        CpuResources::bounded(cpu.capacity())?
    };
    let mut builder = ExecutionContext::builder()
        .cpu_resources(resources)
        .resource_lease(Arc::new(Lease {
            _cpu: cpu,
            _gpu: gpu,
        }));
    if let BackendOptions::Mixed {
        gpu_device,
        gpu_memory_limit_bytes,
        require_gpu,
    } = options
    {
        builder = builder.mode(ExecutionMode::Mixed);
        if let Some(device) = gpu_device {
            builder = builder.gpu_device(device.parse()?);
        }
        if let Some(bytes) = gpu_memory_limit_bytes {
            builder = builder.gpu_memory_limit_bytes(bytes.get());
        }
        if require_gpu {
            builder = builder.require_gpu();
        }
    }
    let context = builder.build()?;
    let report = context.report();
    let mut devices = vec!["cpu".to_owned()];
    if let Some(id) = report.gpu {
        devices.push(id.to_string());
    }
    init.record_backend_environment(BackendEnvironment {
        implementation: format!(
            "physics-runner {} / staged-physics",
            env!("CARGO_PKG_VERSION")
        ),
        devices,
        fallback: report.gpu_diagnostic.map(|why| format!("{why:?}")),
    })?;
    Ok(context)
}

/// Per-run counters measured relative to the end of numerical initialization.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Usage {
    /// Whether the build includes the optional CUDA backend.
    pub cuda_build: bool,
    /// Visible CPU capacity granted for this task.
    pub threads: usize,
    /// Policy selected by Workflow.
    pub mode: String,
    /// A selected device does not imply any dispatched work.
    pub device: Option<String>,
    /// Missing device or initialization reason, if available.
    pub fallback: Option<String>,
    /// Backend callbacks during evolution and observations.
    pub gpu_launches: u64,
    /// Number of transfers to and from the device.
    pub uploads: u64,
    pub downloads: u64,
    /// Staged payload bytes sent to the device.
    pub upload_bytes: u64,
    /// Staged payload bytes returned to the host.
    pub download_bytes: u64,
    /// Time in explicit synchronization, in nanoseconds.
    pub synchronization_ns: u64,
}
impl Usage {
    /// Subtract monotonic counters from the same task-owned context.
    pub fn since(start: &ExecutionReport, now: ExecutionReport) -> Self {
        Self {
            cuda_build: cfg!(feature = "cuda"),
            threads: now.cpu_capacity,
            mode: format!("{:?}", now.mode),
            device: now.gpu.map(|g| g.to_string()),
            fallback: now.gpu_diagnostic.map(|s| format!("{s:?}")),
            gpu_launches: now.gpu_launches - start.gpu_launches,
            uploads: now.transfers.uploads - start.transfers.uploads,
            downloads: now.transfers.downloads - start.transfers.downloads,
            upload_bytes: now.transfers.upload_bytes - start.transfers.upload_bytes,
            download_bytes: now.transfers.download_bytes - start.transfers.download_bytes,
            synchronization_ns: now.transfers.synchronization_ns
                - start.transfers.synchronization_ns,
        }
    }
}
