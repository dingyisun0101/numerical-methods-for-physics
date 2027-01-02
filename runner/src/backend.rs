//! Workflow owns admission and the task scope. Models only consume the agreed width and placement.
use physics_models::Execution;
use scientific_workflow::{
    Device, InitializationContext, Placement, Precision, UnitResult, WishboneActivity,
    WishboneReport,
};
use serde::{Deserialize, Serialize};

/// Keep the existing flat observation format. Only the model knows the unit
/// of work and how many successful operations constitute a scientific step.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Usage {
    #[serde(flatten)]
    pub report: WishboneReport,
    pub gpu_stage: String,
    pub gpu_steps: u64,
    pub required_gpu_steps: bool,
}

/// Retain one measurement interval across suspension, observations and restart replay.
pub(crate) struct Context {
    pub execution: Execution,
    activity: WishboneActivity,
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
        let report = self.activity.report()?;
        Usage::verify(report, self.execution.require_gpu, stage, units, operations)
    }
}

impl Usage {
    /// Compare named dispatch counts against the algorithm's expected stages.
    /// A GPU grant or a different GPU kernel cannot satisfy that contract.
    fn verify(
        report: WishboneReport,
        accelerated: bool,
        stage: &str,
        units: u64,
        operations: &[(&str, u64)],
    ) -> UnitResult<Self> {
        if accelerated && units > 0 {
            let placement_ok = match report.placement {
                Some(Device::Mixed) => report.host_operations > 0,
                Some(Device::Gpu) => {
                    report.preference == Placement::Require(Device::Gpu)
                        && report.host_operations == 0
                }
                _ => false,
            };
            if !placement_ok
                || report.device.is_none()
                || report.gpu_operations.len() != operations.len()
                || operations.iter().any(|&(name, n)| {
                    units
                        .checked_mul(n)
                        .is_none_or(|expected| report.gpu_operations.get(name) != Some(&expected))
                })
            {
                return Err(format!("incomplete accelerated execution for {units} × {stage}, received {:?} and {} host operations", report.gpu_operations, report.host_operations).into());
            }
        } else if report.gpu_dispatches > 0 {
            return Err(format!("unexpected GPU work for {stage}").into());
        }
        Ok(Self {
            required_gpu_steps: matches!(
                report.preference,
                Placement::Require(Device::Gpu | Device::Mixed)
            ),
            gpu_stage: stage.to_owned(),
            gpu_steps: if accelerated { units } else { 0 },
            report,
        })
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

/// Translate the approved width and device choice for the independent models.
pub(crate) fn admit(init: &InitializationContext) -> UnitResult<Context> {
    if let Some(design) = init.design() {
        design.check_precision(init.precision(), init.precision(), Precision::Double)?;
    }
    let activity = init.wishbone_activity()?;
    let execution = Execution {
        precision: match init.precision() {
            Precision::Single => physics_models::Precision::Single,
            Precision::Double => physics_models::Precision::Double,
        },
        require_gpu: matches!(
            init.placement(),
            Placement::Require(Device::Gpu | Device::Mixed)
        ) || (init.placement() == Placement::Prefer(Device::Gpu)
            && activity.has_gpu()),
    };
    Ok(Context {
        execution,
        activity,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn typed_report_preserves_flat_receipts_and_rejects_the_wrong_kernel() -> UnitResult {
        let report = WishboneReport {
            precision: Precision::Double,
            mode: scientific_workflow::WishboneMode::Mixed,
            threads: 2,
            preference: Placement::Require(Device::Mixed),
            placement: Some(Device::Mixed),
            provider: "wishbone".into(),
            device: Some("cuda:0".into()),
            fallback: None,
            host_operations: 1,
            gpu_dispatches: 4,
            gpu_operations: [("stencil".into(), 4)].into(),
        };
        let operations = [("stencil", 1)];
        let mut gpu_only = report.clone();
        gpu_only.placement = Some(Device::Gpu);
        gpu_only.host_operations = 0;
        assert!(Usage::verify(gpu_only.clone(), true, "heat", 4, &operations).is_err());
        gpu_only.preference = Placement::Require(Device::Gpu);
        let strict = Usage::verify(gpu_only, true, "heat", 4, &operations)?;
        assert_eq!(strict.gpu_steps, 4);
        let usage = Usage::verify(report.clone(), true, "forward heat update", 4, &operations)?;
        let value = serde_json::to_value(&usage)?;
        assert!(value.get("report").is_none());
        assert_eq!(value["mode"], "Mixed");
        assert_eq!(value["placement"], "mixed");
        assert_eq!(value["gpu_operations"]["stencil"], 4);
        assert_eq!(value["gpu_steps"], 4);
        assert_eq!(value["required_gpu_steps"], true);
        assert_eq!(serde_json::from_value::<Usage>(value)?.report, report);
        assert!(Usage::verify(report.clone(), false, "heat", 4, &operations).is_err());
        assert!(Usage::verify(report.clone(), true, "heat", 3, &operations).is_err());
        assert!(Usage::verify(report, true, "heat", 4, &[("other", 1)]).is_err());
        Ok(())
    }
}
