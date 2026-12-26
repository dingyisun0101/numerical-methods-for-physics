//! Validate all objective, profile and single-study plans without starting a simulation.
use scientific_workflow::{CheckReport, UnitResult};
use std::{path::Path, process::Command};

#[test]
fn objectives_are_self_contained_in_both_profiles() -> UnitResult {
    let output = tempfile::tempdir()?;
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let invoke = |model: &str, args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_physics-runner"))
            .current_dir(root)
            .env("PHYSICS_OUTPUT", output.path())
            .args(["check", model])
            .args(args)
            .output()
    };
    let check = |model: &str, args: &[&str]| -> UnitResult<Vec<CheckReport>> {
        let out = invoke(model, args)?;
        assert!(
            out.status.success(),
            "{model} {args:?} {}",
            String::from_utf8_lossy(&out.stderr)
        );
        Ok(serde_json::Deserializer::from_slice(&out.stdout)
            .into_iter()
            .collect::<Result<_, _>>()?)
    };
    let mut totals = (0, 0, 0);
    let mut tasks = [0usize; 2];
    for group in ["basic", "advanced"] {
        let before = totals.0;
        for entry in root.join("cases").join(group).read_dir()? {
            let path = entry?.path();
            if !path.join("campaigns").is_dir() {
                continue;
            }
            totals.0 += 1;
            let model = path
                .file_name()
                .unwrap()
                .to_str()
                .unwrap()
                .split_once('-')
                .unwrap()
                .1;
            let default = check(model, &[])?;
            let mut campaigns = path
                .join("campaigns")
                .read_dir()?
                .collect::<Result<Vec<_>, _>>()?;
            campaigns.sort_by_key(|entry| entry.file_name());
            assert_eq!(default.len(), campaigns.len());
            for (plan, entry) in default.iter().zip(campaigns) {
                let folder = entry.path();
                let id = folder.file_name().unwrap().to_str().unwrap();
                assert!(
                    std::fs::read_to_string(folder.join("question.txt"))?
                        .trim()
                        .ends_with('?')
                );
                assert_eq!(
                    plan.studies.len(),
                    folder.join("studies").read_dir()?.count()
                );
                assert!(!plan.studies.is_empty());
                totals.1 += 1;
                totals.2 += plan.studies.len();
                for (i, total) in tasks.iter_mut().enumerate() {
                    let mut args = vec![id];
                    if i == 1 {
                        args.push("--quick");
                    }
                    if cfg!(feature = "cuda") {
                        args.push("--require-gpu");
                    }
                    assert_eq!(check(model, &args)?[0].studies, plan.studies);
                    for study in &plan.studies {
                        let mut opts = args.clone();
                        opts.extend(["--study", study.as_str()]);
                        let tasks = check(model, &opts)?[0].tasks.unwrap();
                        assert!(tasks >= 2);
                        // check() counts tasks in one graph. Each replicate runs all phases.
                        let graph: serde_json::Value = serde_json::from_slice(&std::fs::read(
                            folder
                                .join("studies")
                                .join(study)
                                .join("wf_configs/study.json"),
                        )?)?;
                        assert_eq!(graph["workflow_schema"], 3);
                        let task = &graph["phases"]["simulate"]["tasks"][0];
                        if model == "harmonic-oscillator" {
                            assert_eq!(task["simulation"], model);
                            assert!(task["record"].is_object() && task["run_until"].is_object());
                        } else {
                            assert_eq!(task, &serde_json::json!({"calculation": model}));
                        }
                        let programs = graph["phases"]
                            .as_object()
                            .unwrap()
                            .values()
                            .flat_map(|phase| phase["tasks"].as_array().unwrap())
                            .filter(|task| task.get("program").is_some())
                            .count();
                        let replicates = graph["replicates"].as_u64().unwrap_or(1) as usize;
                        *total += (tasks - programs) * replicates;
                    }
                }
            }
        }
        assert_eq!(totals.0 - before, 5, "{group} models");
    }
    assert_eq!(totals, (10, 11, 44));
    assert_eq!(tasks, [876, 543]);
    assert_eq!(check("ising", &["--study", "scaling"])?[0].tasks, Some(253));
    assert_eq!(
        check("harmonic-oscillator", &["--study", "period-law"])?[0].tasks,
        Some(145)
    );
    for args in [
        &["validation"][..],
        &["equation-of-state", "--study", "transport"],
        &["--quick", "--quick"],
    ] {
        assert!(!invoke("lennard-jones", args)?.status.success());
    }
    assert!(output.path().read_dir()?.next().is_none());
    Ok(())
}
