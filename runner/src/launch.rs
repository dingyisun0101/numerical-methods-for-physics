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
  ./physics check|run MODEL [demonstration|validation|investigation]
      [--study NAME] [--gpu|--require-gpu]

The default is the demonstration campaign on CPU.
Models include harmonic-oscillator, coupled-chain, heat-equation, quantum-tunneling, quantum-wells,
brownian-motion, kepler, ising, capacitor, lennard-jones.";

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
enum Policy {
    Cpu,
    Mixed,
    Require,
}
struct Options<'a> {
    check: bool,
    folder: &'static str,
    campaign: &'a str,
    study: Option<&'a str>,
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
            "harmonic-oscillator" => "cases/01-harmonic-oscillator/campaigns",
            "coupled-chain" => "cases/02-coupled-chain/campaigns",
            "heat-equation" => "cases/03-heat-equation/campaigns",
            "quantum-tunneling" => "cases/04-quantum-tunneling/campaigns",
            "quantum-wells" => "cases/05-quantum-wells/campaigns",
            "brownian-motion" => "cases/06-brownian-motion/campaigns",
            "kepler" => "cases/07-kepler/campaigns",
            "ising" => "cases/08-ising/campaigns",
            "capacitor" => "cases/09-capacitor/campaigns",
            "lennard-jones" => "cases/10-lennard-jones/campaigns",
            _ => return Err(HELP.into()),
        };
        let (mut campaign, mut study, mut policy) = (None, None, Policy::Cpu);
        while let Some(arg) = args.next() {
            match arg {
                "demonstration" | "validation" | "investigation" if campaign.is_none() => {
                    campaign = Some(arg)
                }
                "--gpu" if policy == Policy::Cpu => policy = Policy::Mixed,
                "--require-gpu" if policy == Policy::Cpu => policy = Policy::Require,
                "--study" if study.is_none() => {
                    let id = args.next().ok_or(HELP)?;
                    if id.is_empty() || !id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-')
                    {
                        return Err(HELP.into());
                    }
                    study = Some(id)
                }
                _ => return Err(HELP.into()),
            }
        }
        Ok(Self {
            check,
            folder,
            campaign: campaign.unwrap_or("demonstration"),
            study,
            policy,
        })
    }
}

fn runtime(root: &Path, study: Option<Policy>) -> UnitResult<Value> {
    // A campaign captures the parent and all linked study executables before
    // starting any member. A study workspace holds just its own capture.
    let disk_limit = if study.is_some() { 2_u64 } else { 4_u64 } << 30;
    let mut data = json!({"interface":"headless","storage":{"backend":"filesystem","root":root.join("store")},
        "workspace":{"root":root.join("workspace"),"max_bytes":disk_limit}});
    if let Some(policy) = study {
        if policy != Policy::Cpu && !cfg!(feature = "cuda") {
            return Err("Use ./physics with --gpu or --require-gpu to build CUDA support".into());
        }
        data["threads"] = json!(if cfg!(feature = "cuda") {
            std::thread::available_parallelism()?.get()
        } else {
            1
        });
        data["compute"] = json!({"mode":"auto"});
        if policy != Policy::Cpu {
            data["compute"]["execution"] =
                json!({"mode":"mixed","require_gpu":policy==Policy::Require});
        }
        data["persistence"] = json!({"chunk_target_mb":1,"queue_capacity_mb":4});
    }
    Ok(data)
}

fn render(source: &Path, target: &Path, root: &Path, settings: &Options) -> UnitResult {
    let runner = serde_json::to_string(&env::current_exe()?)?;
    let copy = |name: &Path| -> UnitResult {
        let body = fs::read_to_string(source.join(name))?;
        fs::write(target.join(name), body.replace(r#""@runner@""#, &runner))?;
        Ok(())
    };
    copy(Path::new("campaign.json"))?;
    fs::write(
        target.join("runtime.json"),
        serde_json::to_vec_pretty(&runtime(root, None)?)?,
    )?;
    let config = serde_json::to_vec_pretty(&runtime(root, Some(settings.policy))?)?;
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
        fs::copy(
            source.join(&folder).join("parameters.json"),
            target.join(&folder).join("parameters.json"),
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
    let source = Path::new(settings.folder).join(settings.campaign);
    let temp = tempfile::Builder::new()
        .prefix("physics-input-")
        .tempdir()?;
    render(&source, temp.path(), &root, &settings)?;
    let input = match settings.study {
        Some(id) => {
            let path = temp.path().join("studies").join(id);
            if !path.is_dir() {
                return Err(format!("Study {id} is absent from {}", settings.campaign).into());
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
    let folder = results.join(id);
    fs::create_dir_all(results)?;
    fs::create_dir(&folder)?;
    let mut count = 0;
    for (key, artifact) in &archive.manifest().artifacts {
        if artifact.role != ArtifactRole::Processed {
            continue;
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
            if let Some(fits) = summary["fits"].as_array() {
                for fit in fits {
                    let method = fit["method"].as_str().unwrap_or("unknown");
                    if let Some(order) = fit["order"].as_f64() {
                        println!("{method}  convergence order {order:.6}");
                    }
                    if let (Some(p), Some(s)) = (
                        fit["mass_exponent"].as_f64(),
                        fit["stiffness_exponent"].as_f64(),
                    ) {
                        println!(
                            "{method}  h = {}  mass exponent {p:.6}  stiffness exponent {s:.6}",
                            fit["step"]
                        );
                    }
                }
            }
            count += 1;
        }
    }
    if count == 0 {
        return Err("no processed study summaries in the Workflow archive".into());
    }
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
    fn compute_belongs_only_to_members() -> UnitResult {
        let root = Path::new("/tmp");
        let campaign = runtime(root, None)?;
        assert!(campaign.get("compute").is_none() && campaign.get("threads").is_none());
        let cpu = runtime(root, Some(Policy::Cpu))?;
        assert_eq!(campaign["workspace"]["max_bytes"], 4_u64 << 30);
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
