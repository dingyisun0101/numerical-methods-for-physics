//! Typed calculation results for bounded trajectories and stationary solves.
//! One local sweep member owns one solve. Only its final diagnostic bundle is recorded.
use crate::{
    backend::{self, Usage},
    plot::{self, Curve, Panel},
};
use physics_models::Data;
use scientific_workflow::{
    Calculation, CalculationStep, ComputeRequirement, InitializationContext, UnitResult,
    task::TaskContext,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use std::{
    collections::BTreeSet,
    fs,
    io::{BufWriter, Write},
};

#[derive(Clone, Serialize, Deserialize)]
struct Observation {
    parameters: Value,
    seed: u64,
    data: Data,
    usage: Usage,
}
/// One typed result per parameter selection. The scientific seed and
/// controls travel with the response through every dependent analysis.
macro_rules! bind {
    ($tag:ident,$module:ident,$id:literal) => {
        use physics_models::$module;
        struct $tag($module::Settings);
        #[scientific_workflow::calculation($id, staged)]
        impl Calculation for $tag {
            type Parameters = $module::Settings;
            type Output = Observation;
            const COMPUTE: ComputeRequirement = backend::REQUIREMENT;
            fn define(parameters: Self::Parameters) -> UnitResult<Self> {
                parameters.validate()?;
                Ok(Self(parameters))
            }
            fn calculate(&mut self, init: &InitializationContext) -> UnitResult<Observation> {
                let ctx = backend::admit(init)?;
                let seed = init.shared_seed($id)?;
                let data = $module::solve(&self.0, seed, &ctx)?;
                data.validate()?;
                Ok(Observation {
                    parameters: serde_json::to_value(&self.0)?,
                    seed,
                    data,
                    usage: ctx.usage(),
                })
            }
        }
    };
}
bind!(Heat, heat_equation, "heat-equation");
bind!(Wells, quantum_wells, "quantum-wells");
bind!(Orbit, kepler, "kepler");
bind!(Capacitor, capacitor, "capacitor");

/// A suspended calculation is task-local. The only suspension points are
/// completed numerical blocks. Workflow controls cancellation and repolling.
type Work = std::pin::Pin<Box<dyn std::future::Future<Output = UnitResult<Observation>>>>;

enum Solve<P> {
    Initial(P),
    Active { work: Work, blocks: u64 },
}
impl<P> Solve<P> {
    fn advance(&mut self) -> UnitResult<CalculationStep<Observation>> {
        use std::task::{Context, Poll, Waker};
        let Self::Active { work, blocks } = self else {
            return Err("uninitialized calculation".into());
        };
        match work.as_mut().poll(&mut Context::from_waker(Waker::noop())) {
            Poll::Ready(value) => Ok(CalculationStep::Complete(value?)),
            Poll::Pending => {
                *blocks += 1;
                Ok(CalculationStep::Progress(*blocks))
            }
        }
    }
}

macro_rules! bounded {
    ($tag:ident,$module:ident,$id:literal) => {
        use physics_models::$module;
        struct $tag(Solve<$module::Settings>);
        #[scientific_workflow::calculation($id, staged)]
        impl Calculation for $tag {
            type Parameters = $module::Settings;
            type Output = Observation;
            const COMPUTE: ComputeRequirement = backend::REQUIREMENT;
            fn define(p: Self::Parameters) -> UnitResult<Self> {
                p.validate()?;
                Ok(Self(Solve::Initial(p)))
            }
            fn poll(
                &mut self,
                init: &InitializationContext,
                _member: &str,
            ) -> UnitResult<CalculationStep<Observation>> {
                if let Solve::Initial(p) = &self.0 {
                    let ctx = backend::admit(init)?;
                    let seed = init.shared_seed($id)?;
                    let p = p.clone();
                    self.0 = Solve::Active {
                        blocks: 0,
                        work: Box::pin(async move {
                            let data = $module::solve(&p, seed, &ctx).await?;
                            data.validate()?;
                            Ok(Observation {
                                parameters: serde_json::to_value(&p)?,
                                seed,
                                data,
                                usage: ctx.usage(),
                            })
                        }),
                    };
                }
                self.0.advance()
            }
        }
    };
}
bounded!(Ring, coupled_chain, "coupled-chain");
bounded!(Packet, quantum_tunneling, "quantum-tunneling");
bounded!(Brownian, brownian_motion, "brownian-motion");
bounded!(Ising, ising, "ising");
bounded!(Fluid, lennard_jones, "lennard-jones");

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Analysis {
    model: String,
    study: String,
    objective: Value,
}

fn observations(ctx: &TaskContext, model: &str) -> UnitResult<(Vec<Observation>, Vec<Data>)> {
    let mut results = Vec::new();
    let mut rows = Vec::new();
    for dep in ctx
        .dependencies()
        .calculations()
        .execution_unit(model)
        .iter()
    {
        let mut obs = dep.result::<Observation>()?;
        obs.data.validate()?;
        rows.push(std::mem::take(&mut obs.data));
        results.push(obs);
    }
    if rows.is_empty() {
        return Err("missing calculation dependencies".into());
    }
    Ok((results, rows))
}

#[derive(Serialize, Deserialize)]
struct Estimate {
    seed: u64,
    diffusion: f64,
}

/// Each branch consumes only the result from this replicate's calculation.
pub fn brownian_estimate(estimate: fn(&Data) -> UnitResult<f64>) -> UnitResult {
    let ctx = TaskContext::from_env()?;
    let (inputs, rows) = observations(&ctx, "brownian-motion")?;
    let [row] = rows.as_slice() else {
        return Err("expected one crossover ensemble".into());
    };
    let result = Estimate {
        seed: inputs[0].seed,
        diffusion: estimate(row)?,
    };
    fs::create_dir_all(ctx.output_directory())?;
    fs::write(
        ctx.output_directory().join("estimate.json"),
        serde_json::to_vec(&result)?,
    )?;
    Ok(())
}

fn join_estimates(ctx: &TaskContext, seed: u64, row: &mut Data) -> UnitResult {
    for (phase, key) in [
        ("displacement", "D_msd_late"),
        ("velocity", "D_gk_reintegrated"),
    ] {
        let output = ctx
            .dependencies()
            .programs()
            .in_phase(phase)
            .one()?
            .artifacts()?;
        let value: Estimate = serde_json::from_reader(output.reader("estimate.json")?)?;
        if value.seed != seed || !value.diffusion.is_finite() {
            return Err(format!("invalid {phase} estimate or mismatched replicate").into());
        }
        row.values.insert(key.into(), value.diffusion);
    }
    Ok(())
}

pub fn analyze() -> UnitResult {
    let ctx = TaskContext::from_env()?;
    let spec: Analysis = ctx.parameters("analysis")?;
    let (results, mut rows) = observations(&ctx, &spec.model)?;
    let product = if spec.model == "brownian-motion" && spec.study == "crossover" {
        let [row] = rows.as_mut_slice() else {
            return Err("expected one crossover ensemble".into());
        };
        let seed = results[0].seed;
        join_estimates(&ctx, seed, row)?;
        format!("{}-{seed}", spec.study)
    } else {
        spec.study.clone()
    };
    let (fits, charts) = match spec.model.as_str() {
        "coupled-chain" => coupled_chain::analyze(&rows)?,
        "heat-equation" => heat_equation::analyze(&rows)?,
        "quantum-tunneling" => quantum_tunneling::analyze(&rows)?,
        "quantum-wells" => quantum_wells::analyze(&rows)?,
        "brownian-motion" => brownian_motion::analyze(&rows)?,
        "kepler" => kepler::analyze(&rows)?,
        "ising" => ising::analyze(&rows)?,
        "capacitor" => capacitor::analyze(&rows)?,
        "lennard-jones" => lennard_jones::analyze(&rows)?,
        _ => return Err("unknown study model".into()),
    };
    let folder = ctx.output_directory();
    if spec.study.is_empty()
        || !spec
            .study
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || c == b'-')
    {
        return Err("invalid study identifier".into());
    }
    let path = |tag: &str| folder.join(format!("{product}-{tag}"));
    let usage = results.iter().map(|o| &o.usage);
    let devices: BTreeSet<_> = usage.clone().filter_map(|u| u.device.as_ref()).collect();
    let fallback: BTreeSet<_> = usage.clone().filter_map(|u| u.fallback.as_ref()).collect();
    let gpu_steps: u64 = usage.clone().map(|u| u.gpu_steps).sum();
    let accelerated = usage.filter(|u| u.gpu_steps != 0).count();
    let execution = json!({"cuda_build":results[0].usage.cuda_build,"mode":results[0].usage.mode,"devices":devices,"fallback":fallback,"gpu_steps":gpu_steps,"trajectories":rows.len(),"trajectories_with_gpu_steps":accelerated});
    let series:Vec<_>=rows.iter().zip(&results).map(|(row,o)|json!({"parameters":o.parameters,"seed":o.seed,"usage":o.usage,"metrics":row.values})).collect();
    fs::create_dir_all(folder)?;
    fs::write(
        path("summary.json"),
        serde_json::to_vec_pretty(
            &json!({"objective":spec.objective,"study":spec.study,"product":product,"model":spec.model,"precision":"f64","execution":execution,"fits":fits,"series":series}),
        )?,
    )?;
    let mut traces = BufWriter::new(fs::File::create(path("samples.csv"))?);
    let mut table = BufWriter::new(fs::File::create(path("metrics.csv"))?);
    writeln!(traces, "series,curve,x,y")?;
    writeln!(table, "series,observable,value")?;
    for (i, row) in rows.iter().enumerate() {
        for (k, v) in &row.values {
            writeln!(table, "{i},{k},{v}")?;
        }
        for (name, points) in &row.curves {
            for (x, y) in points {
                writeln!(traces, "{i},{name},{x},{y}")?;
            }
        }
    }
    traces.flush()?;
    table.flush()?;
    let panels = charts.map(|(title, x, y, series)| Panel {
        title,
        x,
        y,
        guide: None,
        equal_scale: title == "orbit",
        lines: series
            .into_iter()
            .zip(
                [
                    "#00776f", "#bd4d23", "#424a82", "#956309", "#ab3879", "#2256ad", "#39751a",
                    "#7f433b",
                ]
                .into_iter()
                .cycle(),
            )
            .map(|((label, points), color)| Curve {
                label,
                color,
                markers: points.len() < 32,
                points,
            })
            .collect(),
    });
    let svg = plot::figure(
        &format!("{}   /   {}", spec.model, spec.study),
        &format!(
            "{} {}    /    reduced units    /    full data in the matching CSV tables",
            rows.len(),
            if rows.len() == 1 {
                "trajectory"
            } else {
                "trajectories"
            }
        ),
        panels,
    )?;
    fs::write(path("figure.svg"), svg)?;
    Ok(())
}
