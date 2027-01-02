//! Workflow owns admission and the task scope. Models only consume the agreed width and placement.
use physics_models::Execution;
use scientific_workflow::{
    BackendOptions, Device, InitializationContext, Placement, Precision, UnitResult,
};
use serde::{Deserialize, Serialize};
use wishbone::runtime::{ExecutionScope, statistics::Statistics};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Usage {
    pub precision: Precision,
    pub threads: usize,
    pub mode: String,
    pub device: Option<String>,
    pub fallback: Option<String>,
    pub gpu_steps: u64,
    pub gpu_stage: String,
    pub host_operations: u64,
    pub gpu_dispatches: u64,
    pub gpu_operations: std::collections::BTreeMap<String, u64>,
    pub required_gpu_steps: bool,
    pub preference: Placement,
    pub placement: Device,
    pub provider: String,
}

pub(crate) struct Context {
    pub execution: Execution,
    scope: ExecutionScope,
    before: Statistics,
    usage: Usage,
}
impl Context {
    pub fn completed(
        &self,
        model: &str,
        parameters: &serde_json::Value,
        data: &physics_models::Data,
    ) -> UnitResult<Usage> {
        let count = |name: &str| {
            parameters[name]
                .as_u64()
                .ok_or_else(|| format!("{model} lacks {name}"))
        };
        let batches = |n: u64| n.div_ceil(physics_models::OBSERVATION_BATCH as u64);
        let (stage, units, ops): (&str, u64, &[(&str, u64)]) = match model {
            "heat-equation" if parameters["method"] == "forward" => {
                ("forward heat update", count("steps")?, &[("stencil", 1)])
            }
            "heat-equation" => (
                "spectral heat multiplier",
                count("steps")?,
                &[("componentwise_multiplication", 1)],
            ),
            "coupled-chain" => (
                "chain update",
                count("steps")?,
                &[
                    ("stencil", 1),
                    ("componentwise_addition", 1),
                    ("linear_combination", 1),
                ],
            ),
            "quantum-tunneling" => (
                "packet split step",
                count("steps")?,
                &[
                    ("fourier_transform", 2),
                    ("componentwise_multiplication", 3),
                ],
            ),
            "quantum-wells" => (
                "probability sample",
                count("steps")? / 4 + 1,
                &[("componentwise_multiplication", 1)],
            ),
            "brownian-motion" => (
                "thermal impulse",
                count("steps")?,
                &[("scalar_multiplication", 1)],
            ),
            "kepler" => (
                "orbital energy batch",
                batches(count("steps")?),
                &[("componentwise_multiplication", 1)],
            ),
            "ising" => (
                "moment batch",
                batches(if parameters["exact"] == true {
                    65536
                } else {
                    count("sweeps")?
                }),
                &[("componentwise_multiplication", 1)],
            ),
            "capacitor" => (
                "Laplacian application",
                data.counts.get("iterations").ok_or("missing CG count")? + 1,
                &[
                    ("scalar_multiplication", 1),
                    ("componentwise_subtraction", 1),
                ],
            ),
            "lennard-jones" => (
                "Verlet update",
                count("warmup")?
                    .checked_add(count("steps")?)
                    .ok_or("step overflow")?,
                &[("scalar_multiplication", 2)],
            ),
            _ => return Err(format!("missing dispatch contract for {model}").into()),
        };
        self.report(stage, units, ops)
    }

    pub fn oscillator(&self, iteration: u64, replayed: u64) -> UnitResult<Usage> {
        self.report(
            "spring force",
            iteration.checked_add(replayed).ok_or("step overflow")?,
            &[("scalar_multiplication", 1)],
        )
    }

    fn report(&self, stage: &str, units: u64, operations: &[(&str, u64)]) -> UnitResult<Usage> {
        let stats = self.scope.statistics().since(&self.before)?;
        let mut usage = self.usage.clone();
        usage.gpu_stage = stage.to_owned();
        for (_, op, _, record) in stats.operations() {
            if record.failures > 0 {
                return Err(format!("failed Wishbone operation {op} during {stage}").into());
            }
            usage.host_operations += record.calls - record.gpu;
            if record.gpu > 0 {
                usage.gpu_dispatches += record.gpu;
                *usage.gpu_operations.entry(op.into()).or_default() += record.gpu;
            }
        }
        if self.execution.require_gpu && units > 0 {
            if usage.host_operations == 0
                || usage.device.is_none()
                || usage.gpu_operations.len() != operations.len()
                || operations.iter().any(|&(name, n)| {
                    usage.gpu_operations.get(name).copied() != units.checked_mul(n)
                })
            {
                return Err(format!("incomplete mixed execution for {units} × {stage}, received {:?} and {} host operations", usage.gpu_operations, usage.host_operations).into());
            }
            usage.gpu_steps = units;
            usage.placement = Device::Mixed;
        } else if usage.gpu_dispatches > 0 {
            return Err(format!("unexpected GPU work for {stage}").into());
        }
        if usage.preference == Placement::Prefer(Device::Gpu) && usage.device.is_none() {
            usage.fallback = Some("no accelerated evolution on this grant".into());
        }
        Ok(usage)
    }
}
pub(crate) fn devices() -> UnitResult<()> {
    println!("CPU capacity = {}", std::thread::available_parallelism()?);
    #[cfg(feature = "cuda")]
    for device in wishbone::runtime::Runtime::devices()? {
        println!("CUDA device = cuda:{}", device.ordinal());
    }
    Ok(())
}

pub(crate) fn admit(init: &InitializationContext, model: &str) -> UnitResult<Context> {
    if let Some(design) = init.design() {
        design.check_precision(init.precision(), init.precision(), Precision::Double)?;
    }
    let scope = init
        .wishbone_scope()
        .ok_or_else(|| format!("missing Wishbone admission for {model}"))?
        .clone();
    let preference = init.placement();
    let required = matches!(preference, Placement::Require(Device::Gpu | Device::Mixed));
    let device = scope.device().map(|d| format!("cuda:{}", d.ordinal()));
    let execution = Execution {
        precision: match init.precision() {
            Precision::Single => physics_models::Precision::Single,
            Precision::Double => physics_models::Precision::Double,
        },
        require_gpu: required || (preference == Placement::Prefer(Device::Gpu) && device.is_some()),
    };
    let usage = Usage {
        precision: init.precision(),
        threads: init
            .cpu_allocation()
            .ok_or("missing CPU allocation")?
            .capacity(),
        mode: match init.worker_policy() {
            BackendOptions::Cpu => "Cpu",
            BackendOptions::Mixed { .. } => "Mixed",
        }
        .into(),
        device,
        fallback: None,
        gpu_steps: 0,
        gpu_stage: String::new(),
        host_operations: 0,
        gpu_dispatches: 0,
        gpu_operations: Default::default(),
        required_gpu_steps: required,
        preference,
        placement: Device::Cpu,
        provider: "wishbone".into(),
    };
    Ok(Context {
        execution,
        before: scope.statistics(),
        scope,
        usage,
    })
}
