//! Typed observation streams for the independent oscillator library.
use crate::backend::{self, Usage};
use harmonic_oscillator::{Oscillator, Parameters};
use scientific_workflow::{
    InitializationContext, UnitResult, Wishbone,
    simulation::{Measurement, RunningSimulation, Simulation},
    state::{StateSchemaProvider, StateTime},
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

/// A validated scientific definition, without a numerical allocation.
struct Spring(Definition);

#[derive(Deserialize)]
struct Definition {
    #[serde(flatten)]
    parameters: Parameters,
    checkpoint_at: Option<u64>,
}

/// Retain the actual restart point with the evidence of the continuation check.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Restart {
    pub checkpoint: Vec<u8>,
    pub checkpoint_sha256: [u8; 32],
    pub comparison_key: Vec<u8>,
    pub verified_steps: u64,
}

/// The model is the only owner of evolving scientific state.
struct Running {
    design: Option<scientific_workflow::StudyDesign>,
    /// Immutable settings to label each series in a local sweep.
    parameters: Parameters,
    /// Continuous trajectory with optional independent restart replay.
    model: Oscillator,
    checkpoint_at: Option<u64>,
    replay: Option<(Oscillator, Restart)>,
    context: backend::Context,
}

/// Recorded only at study boundaries, separate from frequent samples.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Conditions {
    #[serde(default)]
    pub design: Option<scientific_workflow::StudyDesign>,
    /// Parameters actually selected for this simulation.
    pub parameters: Parameters,
    /// Execution provenance for the same simulation.
    pub usage: Usage,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restart: Option<Restart>,
}

#[scientific_workflow::simulation("harmonic-oscillator", adapter = Wishbone)]
impl Simulation for Spring {
    type Parameters = Definition;
    type Running = Running;

    fn observation_schema() -> StateSchemaProvider {
        StateSchemaProvider::new(
            "oscillator.v2",
            br#"{"fields":[{"name":"trajectory"},{"name":"conditions"}]}"#,
        )
    }
    fn define(p: Definition) -> UnitResult<Self> {
        p.parameters.validate()?;
        if p.checkpoint_at == Some(0) {
            return Err("checkpoint must follow a transition".into());
        }
        Ok(Self(p))
    }
    fn start(self, init: &InitializationContext) -> UnitResult<Running> {
        let context = backend::admit(init, "harmonic-oscillator")?;
        let model = Oscillator::start(self.0.parameters, &context.execution)?;
        Ok(Running {
            parameters: self.0.parameters,
            design: init.design().cloned(),
            checkpoint_at: self.0.checkpoint_at,
            replay: None,
            model,
            context,
        })
    }
}
impl RunningSimulation for Running {
    fn time(&self) -> StateTime {
        StateTime::from_iteration(self.model.iteration())
    }
    fn advance(&mut self) -> UnitResult {
        self.model.advance()?;
        let iteration = self.model.iteration();
        if self.checkpoint_at == Some(iteration) {
            let checkpoint = self.model.checkpoint()?;
            let restored =
                Oscillator::restore(self.parameters, &self.context.execution, &checkpoint)?;
            self.replay = Some((
                restored,
                Restart {
                    comparison_key: checkpoint.clone(),
                    checkpoint_sha256: Sha256::digest(&checkpoint).into(),
                    checkpoint,
                    verified_steps: 0,
                },
            ));
        } else if let Some((restored, restart)) = &mut self.replay {
            restored.advance()?;
            restart.verified_steps += 1;
        }
        if let Some((restored, _)) = &self.replay {
            let bits = |model: &Oscillator| -> UnitResult<_> {
                let s = model.sample()?;
                Ok([s.time, s.q, s.v, s.energy].map(f64::to_bits))
            };
            if restored.iteration() != iteration || bits(restored)? != bits(&self.model)? {
                return Err("oscillator restart diverged from continuous trajectory".into());
            }
        }
        Ok(())
    }
    fn observe(&self, name: &str) -> UnitResult<Measurement> {
        match name {
            "trajectory" => Ok(Measurement::new(self.model.sample()?)),
            "conditions" => Ok(Measurement::new(Conditions {
                parameters: self.parameters,
                design: self.design.clone(),
                restart: self.replay.as_ref().map(|(_, restart)| restart.clone()),
                usage: self.context.oscillator(
                    self.model.iteration(),
                    self.replay
                        .as_ref()
                        .map_or(0, |(_, restart)| restart.verified_steps),
                )?,
            })),
            _ => Err(format!("unknown oscillator measurement {name}").into()),
        }
    }
}

#[test]
fn exact_checkpoint_survives_flattened_definition_and_registered_preflight() -> UnitResult {
    use scientific_workflow::{Document, project::Project};
    use std::{fs, path::Path};

    let folder = tempfile::tempdir()?;
    let example = Path::new(env!("CARGO_MANIFEST_DIR")).join(
        "../cases/basic/01-harmonic-oscillator/campaigns/period-scaling/studies/phase/wf_configs",
    );
    let source = folder.path().join("phase");
    let config = source.join("wf_configs");
    fs::create_dir_all(&config)?;
    fs::copy(example.join("study.json"), config.join("study.json"))?;
    let params = fs::read_to_string(example.join("parameters.json"))?;
    let with_token = |token: &str| -> UnitResult<_> {
        fs::write(
            config.join("parameters.json"),
            params.replace(
                "\"checkpoint_at\": 200",
                &format!("\"checkpoint_at\": {token}"),
            ),
        )?;
        Project::new(&source, folder.path().join("output"))?.render_with(None, |_, params| {
            params["analysis"]["objective"] = serde_json::json!({"name": "period-scaling"});
            Ok(())
        })
    };
    let rendered = with_token("9007199254740993.0")?;
    let integer = fs::read_to_string(rendered.input().join("wf_configs/parameters.json"))?;
    let doc = Document::parse(&integer)?;
    let plan = scientific_workflow::config::SweepPlan::new(doc.at("/harmonic-oscillator")?)?;
    let point = plan.select(0)?;
    let p = Definition::deserialize(point.root())?;
    assert_eq!(p.checkpoint_at, Some(9_007_199_254_740_993));
    assert_eq!(p.parameters.mass, 1.);
    assert_eq!(rendered.check()?.members[0].simulations, 2);
    let error = with_token("9007199254740993.1")?.check().unwrap_err();
    let mut source: Option<&(dyn std::error::Error + 'static)> = Some(&error);
    while let Some(cause) = source {
        if cause.to_string().contains("checkpoint_at") {
            return Ok(());
        }
        source = cause.source();
    }
    panic!("missing checkpoint path: {error:?}");
}
