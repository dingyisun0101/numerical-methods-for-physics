//! Render the executable path and operational choices. Workflow owns graph expansion and execution.
use scientific_workflow::{UnitResult, artifact::ArtifactRole, client::Outcome};
use serde_json::{Value, json};
use std::{
    env, fs, io,
    path::{Path, PathBuf},
};

pub const HELP: &str = "Usage
  ./physics devices
  ./physics export RUN_ID
  ./physics check|run MODEL [OBJECTIVE]
      [--quick] [--study NAME [--reuse-from RUN_ID]] [--gpu|--require-gpu]

Run all objectives for one model on CPU. Use --quick for smaller inputs.
Use --reuse-from with a prior standalone study in the same store.

Basic usage
  harmonic-oscillator, kepler, heat-equation, quantum-wells, capacitor
Advanced usage
  coupled-chain, quantum-tunneling, brownian-motion, ising, lennard-jones";

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
enum Policy {
    Cpu,
    Mixed,
    Require,
}
struct Options<'a> {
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
        let folder = match args.next().ok_or(HELP)? {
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
        let mut quick = false;
        let mut reuse = None;
        let (mut campaign, mut study, mut policy) = (None, None, Policy::Cpu);
        while let Some(arg) = args.next() {
            match arg {
                "--quick" if !quick => quick = true,
                id if campaign.is_none() && slug(id) => campaign = Some(id),
                "--gpu" if policy == Policy::Cpu => policy = Policy::Mixed,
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
        if reuse.is_some() && study.is_none() {
            return Err("--reuse-from requires --study NAME".into());
        }
        Ok(Self {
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

fn runtime(root: &Path, study: Option<Policy>) -> UnitResult<Value> {
    // A campaign captures the parent and all linked study executables before
    // starting any member. A study workspace holds just its own capture.
    let disk_limit = if study.is_some() { 2_u64 } else { 12_u64 } << 30;
    let mut data = json!({"interface":"headless","storage":{"backend":"filesystem","root":root.join("store")},
        "workspace":{"root":root.join("workspace"),"max_bytes":disk_limit}});
    if let Some(policy) = study {
        if policy != Policy::Cpu && !cfg!(feature = "cuda") {
            return Err("Use ./physics with --gpu or --require-gpu to build CUDA support".into());
        }
        data["threads"] = json!(std::thread::available_parallelism()?.get());
        data["compute"] = json!({"mode":"auto"});
        if policy != Policy::Cpu {
            data["compute"]["execution"] =
                json!({"mode":"mixed","require_gpu":policy==Policy::Require});
        }
        data["persistence"] = json!({"chunk_target_mb":1,"queue_capacity_mb":64});
    }
    Ok(data)
}

/// Resolve a standalone study's execution from the verified archive inventory.
/// Workflow checks each task's compatibility and committed outputs before reuse.
fn reuse_source(root: &Path, id: &str) -> UnitResult<Value> {
    let storage = scientific_workflow::artifact::StorageLocation::Filesystem {
        root: root.join("store"),
    };
    let archive = scientific_workflow::open_run(&storage, id)?;
    let manifest = archive.manifest();
    if manifest.kind != "study" {
        return Err("--reuse-from requires a standalone study run".into());
    }
    let paths: std::collections::BTreeSet<_> = manifest
        .artifacts
        .keys()
        .filter_map(|key| key.split_once("/raw/").map(|(path, _)| path))
        .filter(|path| path.starts_with("executions/study/"))
        .collect();
    if paths.len() != 1 {
        return Err("expected one unsealed study execution with recorded data".into());
    }
    Ok(json!({"kind":"run","run_id":id,"execution":format!("{}/raw",paths.first().unwrap())}))
}

fn render(source: &Path, target: &Path, root: &Path, settings: &Options) -> UnitResult {
    let runner = serde_json::to_string(&env::current_exe()?)?;
    let objective = json!({
        "name":source.file_name().and_then(|s|s.to_str()).ok_or("invalid objective")?,
        "question":fs::read_to_string(source.join("question.txt"))?.trim(),
        "profile":if settings.quick {"quick"} else {"full"},
        "study_only":settings.study,
    });
    let copy = |name: &Path| -> UnitResult {
        let body = fs::read_to_string(source.join(name))?;
        let mut document: Value = serde_json::from_str(&body.replace(r#""@runner@""#, &runner))?;
        // The engine's default phase concurrency is one, independent of the
        // thread budget. A mixed backend owns an exclusive grant per trajectory.
        if name.ends_with("study.json") && settings.policy == Policy::Cpu {
            document["phases"]["simulate"]["max_concurrency"] =
                json!(std::thread::available_parallelism()?.get());
        }
        if name.ends_with("study.json") && settings.policy != Policy::Cpu {
            let task = &mut document["phases"]["simulate"]["tasks"][0];
            if matches!(
                task["calculation"].as_str(),
                Some("coupled-chain" | "quantum-tunneling")
            ) {
                task["placement"] = json!({"prefer":"gpu"});
            }
        }
        fs::write(target.join(name), serde_json::to_vec_pretty(&document)?)?;
        Ok(())
    };
    copy(Path::new("campaign.json"))?;
    fs::write(
        target.join("runtime.json"),
        serde_json::to_vec_pretty(&runtime(root, None)?)?,
    )?;
    let mut config = runtime(root, Some(settings.policy))?;
    if let Some(id) = settings.reuse {
        config["reuse_from"] = reuse_source(root, id)?;
    }
    let config = serde_json::to_vec_pretty(&config)?;
    for member in fs::read_dir(source.join("studies"))? {
        let member = member?;
        if !member.file_type()?.is_dir() {
            continue;
        }
        let folder = Path::new("studies")
            .join(member.file_name())
            .join("wf_configs");
        fs::create_dir_all(target.join(&folder))?;
        copy(&folder.join("study.json"))?;
        let quick = source.join(&folder).join("quick.json");
        let input = if settings.quick && quick.is_file() {
            quick
        } else {
            source.join(&folder).join("parameters.json")
        };
        let mut parameters: Value = serde_json::from_slice(&fs::read(input)?)?;
        parameters["analysis"]["objective"] = objective.clone();
        fs::write(
            target.join(&folder).join("parameters.json"),
            serde_json::to_vec_pretty(&parameters)?,
        )?;
        fs::write(target.join(folder).join("runtime.json"), &config)?;
    }
    Ok(())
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
            && settings
                .study
                .is_none_or(|id| path.join("studies").join(id).is_dir())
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
    let temp = tempfile::Builder::new()
        .prefix("physics-input-")
        .tempdir()?;
    render(source, temp.path(), root, settings)?;
    let input = match settings.study {
        Some(id) => {
            let path = temp.path().join("studies").join(id);
            if !path.is_dir() {
                return Err(format!("Study {id} is absent from {objective}").into());
            }
            path
        }
        None => temp.path().to_path_buf(),
    };
    let plan = scientific_workflow::check(&input)?;
    println!("{}", serde_json::to_string_pretty(&plan)?);
    if settings.check {
        return Ok(());
    }
    let handle = scientific_workflow::start(&input)?;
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

/// A run with reuse retains its source archive, even for tasks it recomputed.
/// Select only the output directories named by the new run's verified receipts.
fn selected_outputs(
    archive: &scientific_workflow::artifact::RunArchive,
) -> UnitResult<Option<std::collections::BTreeSet<String>>> {
    let manifest = archive.manifest();
    if !manifest.artifacts.keys().any(|k| k.starts_with("reuse/")) {
        return Ok(None);
    }
    let mut outputs = std::collections::BTreeSet::new();
    let mut reused = 0;
    let marker = format!("/{}/", manifest.run_id);
    for key in manifest
        .artifacts
        .keys()
        .filter(|k| k.starts_with("executions/") && k.ends_with("/workflow-result.json"))
    {
        let receipt: Value = serde_json::from_reader(archive.reader(key)?)?;
        // The path is provenance. All subsequent reads stay inside the archive.
        let (_, task) = receipt["output_directory"]
            .as_str()
            .and_then(|path| path.rsplit_once(&marker))
            .ok_or("missing Workflow task output location")?;
        reused += usize::from(task.starts_with("reuse/"));
        outputs.insert(task.to_owned());
    }
    println!("Workflow reused {reused} of {} tasks", outputs.len());
    Ok(Some(outputs))
}

/// Copy verified reader-facing products only. Leave raw data and lifecycle records in Workflow.
fn export(
    storage: &scientific_workflow::artifact::StorageLocation,
    id: &str,
    results: &Path,
) -> UnitResult {
    let archive = scientific_workflow::open_run(storage, id)?;
    if archive.manifest().outcome != Outcome::Completed {
        return Err("Workflow run has not completed successfully".into());
    }
    let selected = selected_outputs(&archive)?;
    let folder = results.join(id);
    fs::create_dir_all(results)?;
    fs::create_dir(&folder)?;
    let mut summaries = Vec::new();
    for (key, artifact) in &archive.manifest().artifacts {
        if artifact.role != ArtifactRole::Processed {
            continue;
        }
        if let Some(dirs) = &selected {
            let (task, _) = key
                .rsplit_once("/artifacts/")
                .ok_or("invalid product location")?;
            if !dirs.contains(task) {
                continue;
            }
        }
        let name = Path::new(key)
            .file_name()
            .ok_or("missing product file name")?;
        let path = folder.join(name);
        let mut file = tempfile::NamedTempFile::new_in(&folder)?;
        io::copy(&mut archive.reader(key)?, &mut file)?;
        file.persist_noclobber(&path)?;
        if key.ends_with("-summary.json") {
            let summary: Value = serde_json::from_reader(fs::File::open(&path)?)?;
            println!("{}  {}", name.to_string_lossy(), summary["execution"]);
            if summary["execution"]["gpu_launches"] == 0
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
            "--gpu --require-gpu",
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
                check: true,
                folder: "",
                campaign: None,
                quick,
                study: None,
                reuse: None,
                policy: Policy::Cpu,
            };
            render(&source, tmp.path(), tmp.path(), &options)?;
            let read = |name: &str| -> UnitResult<Value> {
                Ok(serde_json::from_slice(&fs::read(
                    tmp.path().join("studies/scaling/wf_configs").join(name),
                )?)?)
            };
            let graph = read("study.json")?;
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
        let root = Path::new("/tmp");
        let campaign = runtime(root, None)?;
        assert!(campaign.get("compute").is_none() && campaign.get("threads").is_none());
        let cpu = runtime(root, Some(Policy::Cpu))?;
        assert_eq!(campaign["workspace"]["max_bytes"], 12_u64 << 30);
        assert_eq!(cpu["workspace"]["max_bytes"], 2_u64 << 30);
        assert!(cpu["compute"].get("execution").is_none());
        if cfg!(feature = "cuda") {
            assert_eq!(
                runtime(root, Some(Policy::Require))?["compute"]["execution"]["require_gpu"],
                true
            );
            assert_eq!(
                runtime(root, Some(Policy::Mixed))?["compute"]["execution"]["require_gpu"],
                false
            );
        }
        Ok(())
    }
}
