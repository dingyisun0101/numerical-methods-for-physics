//! Validate all objective, profile and single-study plans without starting a simulation.
use scientific_workflow::{CheckReport, UnitResult};
use std::{path::Path, process::Command};

#[test]
fn objectives_are_self_contained_in_both_profiles() -> UnitResult {
    let output = tempfile::tempdir()?;
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let invoke = |command: &str, model: &str, args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_physics-runner"))
            .current_dir(root)
            .env("PHYSICS_OUTPUT", output.path())
            .args([command, model])
            .args(args)
            .output()
    };
    let check = |model: &str, args: &[&str]| -> UnitResult<Vec<CheckReport>> {
        let out = invoke("check", model, args)?;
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
    let mut tasks = [0u64; 2];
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
            let cpu = check(model, &["--cpu"])?;
            assert_eq!(cpu.len(), default.len());
            for (mixed, host) in default.iter().zip(&cpu) {
                assert_eq!(mixed.studies, host.studies);
                for (a, b) in mixed.members.iter().zip(&host.members) {
                    assert_eq!(a.numerical_tasks()?, b.numerical_tasks()?);
                    assert_eq!(
                        a.placements,
                        [scientific_workflow::Placement::Require(
                            scientific_workflow::Device::Mixed
                        )]
                    );
                    assert_eq!(b.placements, [scientific_workflow::Placement::Auto]);
                }
            }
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
                for study in &plan.studies {
                    let folder = folder.join("studies").join(study).join("wf_configs");
                    let read = |name: &str| -> UnitResult<serde_json::Value> {
                        Ok(serde_json::from_slice(&std::fs::read(folder.join(name))?)?)
                    };
                    let design: scientific_workflow::StudyDesign =
                        serde_json::from_value(read("study.json")?["design"].clone())?;
                    assert!(design.question.ends_with('?'));
                    assert!(!design.quantities.is_empty());
                    assert_eq!(
                        design.analysis_precision,
                        Some(scientific_workflow::Precision::Double)
                    );
                    for source in ["parameters.json", "quick.json"] {
                        if folder.join(source).exists() {
                            let parameters = read(source)?;
                            let inputs = parameters[model].as_object().unwrap();
                            assert!(
                                inputs.len() == design.variables.len()
                                    && inputs
                                        .keys()
                                        .all(|name| design.variables.contains_key(name)),
                                "{model}/{study} {source}"
                            );
                        }
                    }
                }
                for (i, total) in tasks.iter_mut().enumerate() {
                    let mut args = vec![id];
                    if i == 1 {
                        args.push("--quick");
                    }
                    let campaign = &check(model, &args)?[0];
                    // A preview must describe the exact same rendered profile and member order.
                    let out = invoke("plan", model, &args)?;
                    assert!(
                        out.status.success(),
                        "{}",
                        String::from_utf8_lossy(&out.stderr)
                    );
                    let preview: serde_json::Value = serde_json::from_slice(&out.stdout)?;
                    assert_eq!(
                        preview["numerical_invocations"],
                        campaign.numerical_tasks()?
                    );
                    let members = preview["members"].as_array().unwrap();
                    assert_eq!(members.len(), campaign.members.len());
                    for (summary, checked) in members.iter().zip(&campaign.members) {
                        assert_eq!(summary["id"], checked.id);
                        assert_eq!(
                            summary["precision"],
                            serde_json::to_value(checked.precision)?
                        );
                        assert_eq!(summary["numerical_invocations"], checked.numerical_tasks()?);
                        assert_eq!(
                            summary["invocations"],
                            checked.numerical_tasks()? + checked.programs * checked.replicates
                        );
                        assert_eq!(summary["rows"].as_array().unwrap().len(), 0);
                    }
                    assert_eq!(campaign.studies, plan.studies);
                    assert_eq!(campaign.members.len(), plan.studies.len());
                    // Changing precision must preserve the scientific design and device policy.
                    let mut single_args = args.clone();
                    single_args.extend(["--precision", "f32"]);
                    let narrow = &check(model, &single_args)?[0];
                    assert_eq!(narrow.studies, campaign.studies);
                    assert_eq!(narrow.members.len(), campaign.members.len());
                    for (single, original) in narrow.members.iter().zip(&campaign.members) {
                        assert_eq!(original.precision, scientific_workflow::Precision::Double);
                        assert_eq!(single.precision, scientific_workflow::Precision::Single);
                        assert_eq!(single.id, original.id);
                        assert_eq!(single.numerical_tasks()?, original.numerical_tasks()?);
                        assert_eq!(single.placements, original.placements);
                    }
                    *total += campaign.numerical_tasks()?;
                    for (study, member) in plan.studies.iter().zip(&campaign.members) {
                        assert_eq!(member.id, *study);
                        assert!(member.programs >= 1 && member.numerical_tasks()? > 0);
                        assert_eq!(member.simulations > 0, model == "harmonic-oscillator");
                        assert_eq!(member.calculations > 0, model != "harmonic-oscillator");
                        let mut opts = args.clone();
                        opts.extend(["--study", study.as_str()]);
                        let single = &check(model, &opts)?[0];
                        assert_eq!(single.numerical_tasks()?, member.numerical_tasks()?);
                        assert_eq!(single.members[0].placements, member.placements);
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
        &["--require-gpu", "--cpu"],
        &["--require-gpu", "--require-mixed"],
    ] {
        assert!(!invoke("check", "lennard-jones", args)?.status.success());
    }
    use scientific_workflow::{Device, Placement};
    for (flag, device) in [
        ("--require-gpu", Device::Gpu),
        ("--require-mixed", Device::Mixed),
    ] {
        let args = ["--study", "grid", flag];
        let policy = Placement::Require(device);
        let out = invoke("plan", "heat-equation", &args)?;
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let preview: serde_json::Value = serde_json::from_slice(&out.stdout)?;
        assert_eq!(
            preview["active"][0]["placement"],
            serde_json::to_value(policy)?
        );
        assert_eq!(
            check("heat-equation", &args)?[0].members[0].placements,
            [policy]
        );
    }
    let selected = [
        "--quick",
        "--study",
        "grid",
        "--phase",
        "simulate",
        "--workload",
        "heat-equation",
        "--offset",
        "3",
        "--limit",
        "2",
        "--precision",
        "f32",
    ];
    let out = invoke("plan", "heat-equation", &selected)?;
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let preview: serde_json::Value = serde_json::from_slice(&out.stdout)?;
    assert_eq!(preview["precision"], "f32");
    assert_eq!(preview["matching"], 18);
    assert_eq!(preview["active"][0]["placement"]["require"], "mixed");
    let rows = preview["rows"].as_array().unwrap();
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0]["ordinal"], 3);
    assert_eq!(rows[0]["local"]["n"], 32);
    assert_eq!(
        rows[0]["shared"]["analysis"]["objective"]["profile"],
        "quick"
    );
    assert_eq!(
        rows[0]["shared"]["analysis"]["objective"]["study_only"],
        "grid"
    );
    for args in [
        &["--limit", "-1"][..],
        &["--phase", "--cpu"],
        &["--offset", "3", "--offset", "2"],
    ] {
        assert!(!invoke("plan", "heat-equation", args)?.status.success());
    }
    assert!(
        !invoke("check", "heat-equation", &["--limit", "1"])?
            .status
            .success()
    );
    assert!(output.path().read_dir()?.next().is_none());
    Ok(())
}
