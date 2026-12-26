//! Render the executable path and operational choices. Workflow owns graph expansion and execution.
use scientific_workflow::{
    Device, Placement, UnitResult,
    client::Outcome,
    project::{Project, Rendered},
};
use serde_json::{Value, json};
use std::{
    env, fs,
    path::{Path, PathBuf},
};

pub const HELP: &str = "Usage
  ./physics devices
  ./physics export RUN_ID
  ./physics check|run MODEL [OBJECTIVE]
      [--quick] [--precision f32|f64] [--study NAME [--reuse-from RUN_ID]] [--gpu|--require-device|--require-gpu]

Run all objectives for one model on CPU. Use --quick for smaller inputs.
The study selects real precision. --precision overrides it for this run.
Use --gpu to prefer CUDA, --require-device to require initialization, or
--require-gpu for the chain, wave packet or a forward-only heat study.
For heat, use --gpu for all methods or --study alternating --require-gpu.
Use --reuse-from with a prior standalone study in the same store.

Basic usage
  harmonic-oscillator, kepler, heat-equation, quantum-wells, capacitor
Advanced usage
  coupled-chain, quantum-tunneling, brownian-motion, ising, lennard-jones";

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
enum Policy {
    Cpu,
    Mixed,
    Device,
    Require,
}
struct Options<'a> {
    precision: Option<scientific_workflow::Precision>,
    check: bool,
    folder: &'static str,
    campaign: Option<&'a str>,
    quick: bool,
    study: Option<&'a str>,
    reuse: Option<&'a str>,
    policy: Policy,
}
impl<'a> Options<'a> {
    fn parse(args: &'a [String]) -> UnitResult<Self> {
        let mut args = args.iter().map(String::as_str);
        let check = match args.next() {
            Some("check") => true,
            Some("run") => false,
            _ => return Err(HELP.into()),
        };
        let model = args.next().ok_or(HELP)?;
        let folder = match model {
            "harmonic-oscillator" => "cases/basic/01-harmonic-oscillator/campaigns",
            "coupled-chain" => "cases/advanced/02-coupled-chain/campaigns",
            "heat-equation" => "cases/basic/03-heat-equation/campaigns",
            "quantum-tunneling" => "cases/advanced/04-quantum-tunneling/campaigns",
            "quantum-wells" => "cases/basic/05-quantum-wells/campaigns",
            "brownian-motion" => "cases/advanced/06-brownian-motion/campaigns",
            "kepler" => "cases/basic/07-kepler/campaigns",
            "ising" => "cases/advanced/08-ising/campaigns",
            "capacitor" => "cases/basic/09-capacitor/campaigns",
            "lennard-jones" => "cases/advanced/10-lennard-jones/campaigns",
            _ => return Err(HELP.into()),
        };
        let mut precision = None;
        let mut quick = false;
        let mut reuse = None;
        let (mut campaign, mut study, mut policy) = (None, None, Policy::Cpu);
        while let Some(arg) = args.next() {
            match arg {
                "--quick" if !quick => quick = true,
                "--precision" if precision.is_none() => {
                    precision = Some(args.next().ok_or(HELP)?.parse()?)
                }
                id if campaign.is_none() && slug(id) => campaign = Some(id),
                "--gpu" if policy == Policy::Cpu => policy = Policy::Mixed,
                "--require-device" if policy == Policy::Cpu => policy = Policy::Device,
                "--require-gpu" if policy == Policy::Cpu => policy = Policy::Require,
                "--reuse-from" if reuse.is_none() => {
                    let id = args.next().filter(|id| valid_id(id)).ok_or(HELP)?;
                    reuse = Some(id);
                }
                "--study" if study.is_none() => {
                    let id = args.next().ok_or(HELP)?;
                    if !slug(id) {
                        return Err(HELP.into());
                    }
                    study = Some(id)
                }
                _ => return Err(HELP.into()),
            }
        }
        if policy == Policy::Require && !ACCELERATED.contains(&model) {
            return Err(format!(
                "{model} has no CUDA evolution. Use --require-device for initialization only."
            )
            .into());
        }
        if policy != Policy::Cpu && !cfg!(feature = "cuda") {
            return Err("Use ./physics with a GPU option to build CUDA support".into());
        }
        if reuse.is_some() && study.is_none() {
            return Err("--reuse-from requires --study NAME".into());
        }
        Ok(Self {
            precision,
            reuse,
            check,
            folder,
            campaign,
            quick,
            study,
            policy,
        })
    }
}

const ACCELERATED: &[&str] = &["coupled-chain", "heat-equation", "quantum-tunneling"];

fn render(source: &Path, root: &Path, settings: &Options) -> UnitResult<Rendered> {
    let mut project = Project::new(source, root)?.parallel_sweeps();
    if let Some(precision) = settings.precision {
        project = project.precision(precision);
    }
    if settings.quick {
        project = project.profile("quick")?;
    }
    if let Some(id) = settings.reuse {
        project = project.reuse_from(id)?;
    }
    project = match settings.policy {
        Policy::Cpu => project,
        Policy::Mixed | Policy::Device => project
            .mixed(settings.policy == Policy::Device)
            .placement(ACCELERATED, Placement::Prefer(Device::Gpu)),
        Policy::Require => project
            .mixed(true)
            .placement(&[], Placement::Require(Device::Gpu)),
    };
    let objective = json!({
        "name":source.file_name().and_then(|s|s.to_str()).ok_or("invalid objective")?,
        "question":fs::read_to_string(source.join("question.txt"))?.trim(),
        "profile":if settings.quick {"quick"} else {"full"},
        "study_only":settings.study,
    });
    project.render_with(settings.study, |id, parameters| {
        // A strict placement applies to every trajectory in this study, including sweeps.
        if settings.policy == Policy::Require
            && let Some(heat) = parameters.get("heat-equation")
        {
            let method = &heat["method"];
            let forward_only = method == "forward"
                || method["$sweep"].as_array().is_some_and(|methods| {
                    !methods.is_empty() && methods.iter().all(|m| m == "forward")
                });
            if !forward_only {
                return Err(format!(
                    "Heat study {id} includes CPU Fourier methods. Use --gpu for the full campaign or --study alternating --require-gpu for forward Euler."
                ).into());
            }
        }
        parameters["analysis"]["objective"] = objective.clone();
        Ok(())
    })
}

pub fn execute(args: &[String]) -> UnitResult {
    let root = env::current_dir()?.join(
        env::var_os("PHYSICS_OUTPUT")
            .map(PathBuf::from)
            .unwrap_or_else(|| "runs".into()),
    );
    if let [command, id] = args
        && command == "export"
    {
        if !valid_id(id) {
            return Err("Expected a Workflow run ID".into());
        }
        let storage = scientific_workflow::artifact::StorageLocation::Filesystem {
            root: root.join("store"),
        };
        return export(&storage, id, &root.join("results"));
    }
    let settings = Options::parse(args)?;
    let mut objectives = Vec::new();
    for entry in fs::read_dir(settings.folder)? {
        let path = entry?.path();
        if path.join("campaign.json").is_file()
            && settings.campaign.is_none_or(|name| path.ends_with(name))
            && match settings.study {
                Some(id) => Project::studies(&path)?.iter().any(|s| s == id),
                None => true,
            }
        {
            objectives.push(path);
        }
    }
    if objectives.is_empty() || (settings.study.is_some() && objectives.len() != 1) {
        return Err(format!(
            "Unknown or ambiguous objective/study in {}",
            settings.folder
        )
        .into());
    }
    objectives.sort();
    for source in objectives {
        run(&settings, &source, &root)?;
    }
    Ok(())
}

pub(crate) fn slug(id: &str) -> bool {
    id.starts_with(|c: char| c.is_ascii_alphanumeric())
        && id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-')
}

fn run(settings: &Options, source: &Path, root: &Path) -> UnitResult {
    let objective = source
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or("invalid objective")?;
    let question = fs::read_to_string(source.join("question.txt"))?;
    eprintln!("{objective}  {}", question.trim());
    let input = render(source, root, settings)?;
    let plan = input.check()?;
    println!("{}", serde_json::to_string_pretty(&plan)?);
    if settings.check {
        return Ok(());
    }
    let handle = input.start()?;
    println!("Workflow run {}", handle.run_id);
    let status = handle.wait()?;
    if status.outcome != Outcome::Completed {
        return Err(format!(
            "Workflow {:?}. {}",
            status.outcome,
            status.message.unwrap_or_default()
        )
        .into());
    }
    export(&handle.storage, &handle.run_id, &root.join("results"))
}

fn valid_id(id: &str) -> bool {
    id.starts_with(|c: char| c.is_ascii_alphanumeric())
        && id
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.'))
}

/// Copy verified reader-facing products only. Leave raw data and lifecycle records in Workflow.
fn export(
    storage: &scientific_workflow::artifact::StorageLocation,
    id: &str,
    results: &Path,
) -> UnitResult {
    let archive = scientific_workflow::open_run(storage, id)?;
    let products = archive.results()?;
    if products.reused() > 0 {
        println!(
            "Workflow reused {} of {} tasks",
            products.reused(),
            products.tasks().len()
        );
    }
    let folder = results.join(id);
    products.export_to(&folder)?;
    let mut summaries = Vec::new();
    for product in products.processed() {
        let key = &product.key;
        if key.ends_with("-summary.json") {
            let name = Path::new(key)
                .file_name()
                .ok_or("missing product filename")?;
            let path = folder.join(name);
            let summary: Value = serde_json::from_reader(fs::File::open(&path)?)?;
            println!("{}  {}", name.to_string_lossy(), summary["execution"]);
            if summary["execution"]["gpu_steps"] == 0
                && summary["execution"]["devices"]
                    .as_array()
                    .is_some_and(|d| !d.is_empty())
            {
                println!(
                    "GPU initialized, zero numerical dispatches. This calculation ran on CPU."
                );
            }
            summaries.push(summary);
        }
    }
    crate::results::write(&folder, &summaries)?;
    println!("Results in {}", folder.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn run_id_is_one_path_component() {
        assert!(valid_id("20261222T224030.234575132Z"));
        for invalid in ["", ".", "..", "/a", "a/b", "../store", "a\\b"] {
            assert!(!valid_id(invalid));
        }
    }
    #[test]
    fn reject_conflicts_and_traversal() {
        for extra in [
            "--precision",
            "--precision f16",
            "--precision f32 --precision f64",
            "--gpu --require-gpu",
            "--gpu --require-device",
            "--require-gpu",
            "--study ../../other",
            "--reuse-from 123",
            "--study phase --reuse-from ../123",
            "--study phase --reuse-from 123 --reuse-from 123",
            "--study",
            ".",
            "--cpuu",
        ] {
            let args: Vec<_> = format!("run harmonic-oscillator {extra}")
                .split_whitespace()
                .map(str::to_owned)
                .collect();
            assert!(Options::parse(&args).is_err());
        }
    }
    #[test]
    fn profile_and_parallelism_reach_the_effective_inputs() -> UnitResult {
        let tmp = tempfile::tempdir()?;
        let source = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../cases/advanced/08-ising/campaigns/critical-behavior");
        for (quick, largest) in [(false, 64), (true, 24)] {
            let options = Options {
                precision: Some(scientific_workflow::Precision::Single),
                check: true,
                folder: "",
                campaign: None,
                quick,
                study: None,
                reuse: None,
                policy: Policy::Cpu,
            };
            let rendered = render(&source, tmp.path(), &options)?;
            let read = |name: &str| -> UnitResult<Value> {
                Ok(serde_json::from_slice(&fs::read(
                    rendered
                        .input()
                        .join("studies/scaling/wf_configs")
                        .join(name),
                )?)?)
            };
            let graph = read("study.json")?;
            assert_eq!(graph["precision"], "f32");
            let runtime = read("runtime.json")?;
            assert_eq!(
                graph["phases"]["simulate"]["max_concurrency"],
                runtime["threads"]
            );
            assert_eq!(
                runtime["threads"],
                std::thread::available_parallelism()?.get()
            );
            let params = read("parameters.json")?;
            assert_eq!(
                params["ising"]["n"]["$sweep"]
                    .as_array()
                    .unwrap()
                    .last()
                    .unwrap(),
                largest
            );
            assert_eq!(params["analysis"]["objective"]["name"], "critical-behavior");
        }
        Ok(())
    }

    #[test]
    fn compute_belongs_only_to_members() -> UnitResult {
        let root = tempfile::tempdir()?;
        let source = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../cases/advanced/02-coupled-chain/campaigns/wave-transport");
        for policy in [Policy::Cpu, Policy::Mixed, Policy::Device, Policy::Require] {
            let options = Options {
                precision: None,
                check: true,
                folder: "",
                campaign: None,
                quick: true,
                study: None,
                reuse: None,
                policy,
            };
            let rendered = render(&source, root.path(), &options)?;
            let read = |name: &str| -> UnitResult<Value> {
                Ok(serde_json::from_slice(&fs::read(
                    rendered.input().join(name),
                )?)?)
            };
            let campaign = read("runtime.json")?;
            assert!(campaign.get("compute").is_none() && campaign.get("threads").is_none());
            let runtime = read("studies/pulse/wf_configs/runtime.json")?;
            let graph = read("studies/pulse/wf_configs/study.json")?;
            let task = &graph["phases"]["simulate"]["tasks"][0];
            if policy == Policy::Cpu {
                assert!(runtime["compute"].get("execution").is_none());
                assert!(task.get("placement").is_none());
            } else {
                assert_eq!(
                    runtime["compute"]["execution"]["require_gpu"],
                    policy != Policy::Mixed
                );
                let key = if policy == Policy::Require {
                    "require"
                } else {
                    "prefer"
                };
                assert_eq!(task["placement"][key], "gpu");
            }
        }
        Ok(())
    }
}
