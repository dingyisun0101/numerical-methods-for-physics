//! Analysis program consuming only the prerequisites selected by Workflow.
use crate::{charts, oscillator::Conditions};
use harmonic_oscillator::{
    Method, Parameters, Sample,
    analysis::{self, Metrics},
};
use scientific_workflow::{
    UnitResult,
    persistence::{JsonPayloadDecoderRegistry, StoredStateSeriesReader},
    task::TaskContext,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

pub use harmonic_oscillator::analysis::{METHODS, Study};
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Settings {
    study: Study,
    objective: Value,
    at_time: Option<f64>,
}

/// A recorded trajectory, its immutable settings and derived diagnostics.
#[derive(Serialize)]
pub struct Row {
    pub task: String,
    /// All recorded transitions. A common comparison time can select a shorter prefix.
    pub recorded_iterations: u64,
    pub conditions: Conditions,
    pub metrics: Metrics,
    #[serde(skip)]
    pub samples: Vec<Sample>,
}
impl Row {
    pub fn parameters(&self) -> Parameters {
        self.conditions.parameters
    }
    pub fn selected(&self) -> &[Sample] {
        &self.samples[..=self.metrics.transitions]
    }
}

pub fn analyze() -> UnitResult {
    let context = TaskContext::from_env()?;
    let settings: Settings = context.parameters("analysis")?;
    if (settings.study == Study::Convergence) != settings.at_time.is_some() {
        return Err("only convergence requires a matched at_time".into());
    }
    let mut rows = Vec::new();
    let recordings = context
        .dependencies()
        .recordings()
        .execution_unit("harmonic-oscillator");
    for recording in recordings.iter() {
        let decoders = JsonPayloadDecoderRegistry::new()
            .with_json_field::<Sample>("trajectory")?
            .with_json_field::<Conditions>("conditions")?;
        let reader = StoredStateSeriesReader::from_artifacts(recording.artifacts()?, decoders)?;
        let boundaries = reader.read_stream_as_state_series("conditions")?;
        let end = boundaries
            .iter()
            .next_back()
            .ok_or("missing final conditions")?;
        if end.time().iteration() != recording.final_iteration() {
            return Err("stale final conditions".into());
        }
        let conditions = end.payload::<Conditions>("conditions")?.clone();
        let trajectory = reader.read_stream_as_state_series("trajectory")?;
        let mut samples = Vec::with_capacity(trajectory.len());
        for state in trajectory.iter() {
            if state.time().iteration() != samples.len() as u64 {
                return Err("missing trajectory iteration".into());
            }
            samples.push(*state.payload::<Sample>("trajectory")?);
        }
        if samples.len() as u64 != recording.final_iteration() + 1 {
            return Err("missing terminal sample".into());
        }
        let metrics = analysis::measure_recorded(
            conditions.parameters,
            &samples,
            settings.at_time,
            match conditions.usage.report.precision {
                scientific_workflow::Precision::Single => physics_models::Precision::Single,
                scientific_workflow::Precision::Double => physics_models::Precision::Double,
            },
        )?;
        rows.push(Row {
            task: recording.task().into(),
            recorded_iterations: recording.final_iteration(),
            conditions,
            metrics,
            samples,
        });
    }
    publish(
        context.output_directory(),
        settings.study,
        &settings.objective,
        &rows,
    )
}

/// Stable output order regardless of completion order.
pub fn group(rows: &[Row], method: Method) -> Vec<&Row> {
    let mut selected: Vec<_> = rows
        .iter()
        .filter(|r| r.parameters().method == method)
        .collect();
    selected.sort_by(|a, b| a.parameters().step.total_cmp(&b.parameters().step));
    selected
}

fn fits(study: Study, rows: &[Row]) -> UnitResult<Vec<Value>> {
    let observations: Vec<_> = rows
        .iter()
        .map(|row| analysis::Observation {
            parameters: row.parameters(),
            metrics: row.metrics.clone(),
        })
        .collect();
    analysis::fits(study, &observations)
}

fn publish(folder: &Path, study: Study, objective: &Value, rows: &[Row]) -> UnitResult {
    let name = serde_json::to_value(study)?;
    let id = name.as_str().ok_or("invalid study name")?;
    let path = |suffix: &str| folder.join(format!("{id}-{suffix}"));
    let estimates = fits(study, rows)?;
    let usage = rows.iter().map(|r| &r.conditions.usage);
    let devices: std::collections::BTreeSet<_> = usage
        .clone()
        .filter_map(|u| u.report.device.as_deref())
        .collect();
    let fallback: std::collections::BTreeSet<_> = usage
        .clone()
        .filter_map(|u| u.report.fallback.as_deref())
        .collect();
    let gpu_steps: u64 = usage.clone().map(|u| u.gpu_steps).sum();
    let accelerated = usage.filter(|u| u.gpu_steps > 0).count();
    let first = &rows[0].conditions.usage.report;
    if rows
        .iter()
        .any(|r| r.conditions.usage.report.precision != first.precision)
    {
        return Err("inconsistent precision within an oscillator study".into());
    }
    let summary = json!({"design":rows[0].conditions.design,"objective":objective,"model":"harmonic-oscillator","study":study,"units":"dimensionless","precision":first.precision,
        "execution":{"mode":first.mode,"cuda_build":cfg!(feature="cuda"),"devices":devices,
                     "fallback":fallback,"gpu_steps":gpu_steps,"trajectories":rows.len(),
                     "trajectories_with_gpu_steps":accelerated},
        "fits":estimates,"series":rows});
    let svg = charts::oscillator(study, rows)?;
    fs::create_dir_all(folder)?;
    fs::write(path("summary.json"), serde_json::to_vec_pretty(&summary)?)?;
    fs::write(path("figure.svg"), svg)?;
    let mut table = BufWriter::new(File::create(path("metrics.csv"))?);
    let mut traces = BufWriter::new(File::create(path("samples.csv"))?);
    writeln!(
        table,
        "series,method,mass,stiffness,h,h_omega,time,joint_error,min_E_over_E0,max_E_over_E0,phase_drift_rad,cycles,measured_period,exact_period"
    )?;
    writeln!(
        traces,
        "series,iteration,time,q,v,E,E_over_E0,exact_q,exact_v"
    )?;
    let optional = |v: Option<f64>| v.map(|x| x.to_string()).unwrap_or_default();
    for (i, row) in rows.iter().enumerate() {
        let p = row.parameters();
        let m = &row.metrics;
        writeln!(
            table,
            "{i},{:?},{},{},{},{},{},{},{},{},{},{},{},{}",
            p.method,
            p.mass,
            p.stiffness,
            p.step,
            p.step * p.omega(),
            m.end_time,
            m.joint_error,
            m.min_energy_ratio,
            m.max_energy_ratio,
            optional(m.phase_drift_rad),
            m.complete_cycles,
            optional(m.period),
            m.reference_period
        )?;
        for (n, s) in row.selected().iter().enumerate() {
            let (q, v) = p.exact(s.time);
            writeln!(
                traces,
                "{i},{n},{},{},{},{},{},{q},{v}",
                s.time,
                s.q,
                s.v,
                s.energy,
                s.energy / row.samples[0].energy
            )?;
        }
    }
    table.flush()?;
    traces.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests;
