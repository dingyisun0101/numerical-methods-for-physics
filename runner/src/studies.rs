//! Typed calculation results for bounded trajectories and stationary solves.
//! One local sweep member owns one solve. Only its final diagnostic bundle is recorded.
use crate::{
    backend::{self, Usage},
    plot::{self, Curve, Panel},
};
use physics_models::Data;
use scientific_workflow::{
    Calculation, CalculationStep, InitializationContext, UnitResult, Wishbone,
    task::{Bounded, TaskContext, progress},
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
    #[serde(default)]
    design: Option<scientific_workflow::StudyDesign>,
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
        #[scientific_workflow::calculation($id, adapter = Wishbone)]
        impl Calculation for $tag {
            type Parameters = $module::Settings;
            type Output = Observation;
            fn define(parameters: Self::Parameters) -> UnitResult<Self> {
                parameters.validate()?;
                Ok(Self(parameters))
            }
            fn calculate(&mut self, init: &InitializationContext) -> UnitResult<Observation> {
                let ctx = backend::admit(init)?;
                let seed = init.shared_seed($id)?;
                let data = $module::solve(&self.0, seed, &ctx.execution)?;
                data.validate()?;
                let parameters = serde_json::to_value(&self.0)?;
                Ok(Observation {
                    design: init.design().cloned(),
                    usage: ctx.completed($id, &parameters, &data)?,
                    parameters,
                    seed,
                    data,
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
enum Solve<P> {
    Initial(P),
    Active(Bounded<Observation>),
}

macro_rules! bounded {
    ($tag:ident,$module:ident,$id:literal) => {
        use physics_models::$module;
        struct $tag(Solve<$module::Settings>);
        #[scientific_workflow::calculation($id, adapter = Wishbone)]
        impl Calculation for $tag {
            type Parameters = $module::Settings;
            type Output = Observation;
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
                    let design = init.design().cloned();
                    let p = p.clone();
                    self.0 = Solve::Active(Bounded::new(async move {
                        let data = $module::solve(&p, seed, &ctx.execution, progress).await?;
                        data.validate()?;
                        let parameters = serde_json::to_value(&p)?;
                        Ok(Observation {
                            design,
                            usage: ctx.completed($id, &parameters, &data)?,
                            parameters,
                            seed,
                            data,
                        })
                    }));
                }
                let Solve::Active(work) = &mut self.0 else {
                    return Err("calculation did not initialize".into());
                };
                work.advance()
            }
        }
    };
}
bounded!(Ring, coupled_chain, "coupled-chain");
bounded!(Packet, quantum_tunneling, "quantum-tunneling");
bounded!(Brownian, brownian_motion, "brownian-motion");
bounded!(Ising, ising, "ising");
bounded!(Fluid, lennard_jones, "lennard-jones");

#[derive(scientific_workflow::Decode)]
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
    if results.iter().any(|o| {
        o.usage.report.precision != results[0].usage.report.precision
            || o.design != results[0].design
    }) {
        return Err("inconsistent precision or design within a calculation study".into());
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
    let spec: Analysis = ctx.decode_parameters("analysis")?;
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
    let predictor = |name: &str| {
        results[0]
            .design
            .as_ref()
            .and_then(|design| design.variables.get(name))
            == Some(&scientific_workflow::VariableRole::Predictor)
    };
    let (fits, charts) = match spec.model.as_str() {
        "coupled-chain" => coupled_chain::analyze(&rows)?,
        "heat-equation" => {
            use heat_equation::Comparison;
            let comparison = if predictor("mode") {
                Comparison::ModeScan
            } else if spec.study == "cooling" {
                Comparison::Methods
            } else {
                Comparison::Profile
            };
            heat_equation::analyze(&rows, comparison)?
        }
        "quantum-tunneling" => quantum_tunneling::analyze(&rows)?,
        "quantum-wells" => quantum_wells::analyze(&rows)?,
        "brownian-motion" => brownian_motion::analyze(&rows)?,
        "kepler" => kepler::analyze(&rows, predictor("axis"))?,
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
    let devices: BTreeSet<_> = usage
        .clone()
        .filter_map(|u| u.report.device.as_ref())
        .collect();
    let fallback: BTreeSet<_> = usage
        .clone()
        .filter_map(|u| u.report.fallback.as_ref())
        .collect();
    let gpu_steps: u64 = usage.clone().map(|u| u.gpu_steps).sum();
    let accelerated = usage.filter(|u| u.gpu_steps != 0).count();
    let execution = json!({"cuda_build":cfg!(feature="cuda"),"mode":results[0].usage.report.mode,"devices":devices,"fallback":fallback,"gpu_steps":gpu_steps,"trajectories":rows.len(),"trajectories_with_gpu_steps":accelerated});
    let series:Vec<_>=rows.iter().zip(&results).map(|(row,o)|json!({"parameters":o.parameters,"seed":o.seed,"usage":o.usage,"metrics":row.values,"counts":row.counts,"flags":row.flags,"unresolved":row.unresolved})).collect();
    fs::create_dir_all(folder)?;
    fs::write(
        path("summary.json"),
        serde_json::to_vec_pretty(
            &json!({"design":results[0].design,"objective":spec.objective,"study":spec.study,"product":product,"model":spec.model,"precision":results[0].usage.report.precision,"execution":execution,"fits":fits,"series":series}),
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
                points: points.into_iter().collect(),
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

#[test]
fn analysis_decodes_the_injected_objective_and_pinpoints_invalid_fields() -> UnitResult {
    use scientific_workflow::Document;
    let input =
        r#"{"analysis":{"model":"heat-equation","study":"grid","objective":{"profile":"quick"}}}"#;
    let spec: Analysis = Document::parse(input)?.at("/analysis")?.decode()?;
    assert_eq!(spec.objective["profile"], "quick");
    let invalid = input.replace(r#""grid""#, "7");
    let err = Document::parse(&invalid)?
        .at("/analysis")?
        .decode::<Analysis>()
        .err()
        .unwrap();
    assert!(err.to_string().contains("/analysis/study"), "{err}");
    let unknown = input.replace(r#""grid""#, r#""grid","extra":false"#);
    assert!(
        Document::parse(&unknown)?
            .at("/analysis")?
            .decode::<Analysis>()
            .is_err()
    );
    Ok(())
}
