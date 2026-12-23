//! Workflow bindings for bounded trajectories and stationary solves.
//! One local sweep member owns one solve. Only its final diagnostic bundle is recorded.
use crate::{
    backend::{self, Usage},
    plot::{self, Curve, Panel},
};
use physics_models::Data;
use scientific_workflow::{
    ComputeRequirement, InitializationContext, UnitResult,
    persistence::{JsonPayloadDecoderRegistry, StoredStateSeriesReader},
    simulation::{Measurement, RunningSimulation, Simulation},
    state::{StateSchemaProvider, StateTime},
    task::TaskContext,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use staged_math::execution::ExecutionContext;
use std::{
    collections::BTreeSet,
    fs,
    io::{BufWriter, Write},
};

#[derive(Clone, Serialize, Deserialize)]
struct Observation {
    parameters: Value,
    seed: u64,
    data: Option<Data>,
    usage: Usage,
}
struct Trial<P> {
    parameters: P,
    seed: u64,
    context: ExecutionContext,
    solve: fn(&P, u64, &ExecutionContext) -> UnitResult<Data>,
    result: Observation,
}
impl<P: Send + 'static> RunningSimulation for Trial<P> {
    fn time(&self) -> StateTime {
        StateTime::from_iteration(u64::from(self.result.data.is_some()))
    }
    fn advance(&mut self) -> UnitResult {
        if self.result.data.is_some() {
            return Err("a member advances one complete solve".into());
        }
        let before = self.context.report();
        let data = (self.solve)(&self.parameters, self.seed, &self.context)?;
        data.validate()?;
        self.result.usage = Usage::since(&before, self.context.report());
        self.result.data = Some(data);
        Ok(())
    }
    fn observe(&self, name: &str) -> UnitResult<Measurement> {
        if name != "diagnostics" {
            return Err("unknown observable".into());
        }
        Ok(Measurement::new(self.result.clone()))
    }
}

macro_rules! bind {
    ($tag:ident,$module:ident,$id:literal) => {
        use physics_models::$module;
        struct $tag($module::Settings);
        #[scientific_workflow::simulation($id)]
        impl Simulation for $tag {
            type Parameters = $module::Settings;
            type Running = Trial<Self::Parameters>;
            const COMPUTE: ComputeRequirement = backend::REQUIREMENT;
            fn observation_schema() -> StateSchemaProvider {
                StateSchemaProvider::new($id, br#"{"fields":[{"name":"diagnostics"}]}"#)
            }
            fn define(p: Self::Parameters) -> UnitResult<Self> {
                p.validate()?;
                Ok(Self(p))
            }
            fn start(self, init: &InitializationContext) -> UnitResult<Self::Running> {
                let context = backend::admit(init)?;
                let seed = init.shared_seed($id)?;
                let result = Observation {
                    parameters: serde_json::to_value(&self.0)?,
                    seed,
                    data: None,
                    usage: Usage::since(&context.report(), context.report()),
                };
                Ok(Trial {
                    context,
                    seed,
                    parameters: self.0,
                    solve: $module::solve,
                    result,
                })
            }
        }
    };
}
bind!(Model2, coupled_chain, "coupled-chain");
bind!(Model3, heat_equation, "heat-equation");
bind!(Model4, quantum_tunneling, "quantum-tunneling");
bind!(Model5, quantum_wells, "quantum-wells");
bind!(Model6, brownian_motion, "brownian-motion");
bind!(Model7, kepler, "kepler");
bind!(Model8, ising, "ising");
bind!(Model9, capacitor, "capacitor");
bind!(Model10, lennard_jones, "lennard-jones");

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
    for dep in ctx.dependencies().recordings().execution_unit(model).iter() {
        let decoder =
            JsonPayloadDecoderRegistry::new().with_json_field::<Observation>("diagnostics")?;
        let reader = StoredStateSeriesReader::from_artifacts(dep.artifacts()?, decoder)?;
        let states = reader.read_stream_as_state_series("diagnostics")?;
        let last = states.iter().next_back().ok_or("missing observation")?;
        if last.time().iteration() != 1 || dep.final_iteration() != 1 {
            return Err("incomplete trajectory".into());
        }
        let mut obs = last.payload::<Observation>("diagnostics")?.clone();
        rows.push(obs.data.take().ok_or("empty diagnostic bundle")?);
        results.push(obs);
    }
    if rows.is_empty() {
        return Err("missing simulation dependencies".into());
    }
    Ok((results, rows))
}

#[derive(Serialize, Deserialize)]
struct Estimate {
    seed: u64,
    diffusion: f64,
}

/// Each branch consumes only the recording from this replicate's simulation.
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
    let launches: u64 = usage.clone().map(|u| u.gpu_launches).sum();
    let accelerated = usage.filter(|u| u.gpu_launches != 0).count();
    let execution = json!({"cuda_build":results[0].usage.cuda_build,"mode":results[0].usage.mode,"devices":devices,"fallback":fallback,"gpu_launches":launches,"trajectories":rows.len(),"trajectories_with_gpu_launches":accelerated});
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
