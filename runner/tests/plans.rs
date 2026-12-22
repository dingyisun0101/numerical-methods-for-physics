//! Workflow validation only. No simulation, output archive or CUDA initialization.
use scientific_workflow::{CheckReport, UnitResult};
use std::process::Command;

#[test]
fn each_study_expands_one_local_sweep_and_one_analysis() -> UnitResult {
    let root = tempfile::tempdir()?;
    let check_model = |model: &str, args: &[&str]| -> UnitResult<CheckReport> {
        let output = Command::new(env!("CARGO_BIN_EXE_physics-runner"))
            .current_dir(
                std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                    .parent()
                    .unwrap(),
            )
            .env("PHYSICS_OUTPUT", root.path())
            .args(["check", model])
            .args(args)
            .output()?;
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        Ok(serde_json::from_slice(&output.stdout)?)
    };
    let check = |args: &[&str]| check_model("harmonic-oscillator", args);
    let cases = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .join("cases");
    let mut plans = 0;
    for entry in cases.read_dir()? {
        let path = entry?.path();
        if !path.join("campaigns").is_dir() {
            continue;
        }
        let model = path
            .file_name()
            .unwrap()
            .to_str()
            .unwrap()
            .split_once('-')
            .unwrap()
            .1;
        for name in ["demonstration", "validation", "investigation"] {
            let mut args = vec![name];
            if cfg!(feature = "cuda") {
                args.push("--require-gpu");
            }
            let campaign = check_model(model, &args)?;
            assert!(!campaign.studies.is_empty());
            for member in campaign.studies {
                let mut opts = args.clone();
                opts.extend(["--study", member.as_str()]);
                let plan = check_model(model, &opts)?;
                assert!(
                    plan.tasks.is_some_and(|tasks| tasks >= 2),
                    "{model} {name} {member}"
                );
                plans += 1;
            }
        }
    }
    assert_eq!(plans, 44);
    for (campaign, study, expected) in [
        ("demonstration", "phase", 3),
        ("validation", "convergence", 7),
        ("validation", "stability", 21),
        ("investigation", "period-law", 37),
    ] {
        let plan = check(&[campaign, "--study", study])?;
        assert_eq!(plan.tasks, Some(expected));
    }
    assert_eq!(
        check(&["validation"])?.studies,
        ["convergence", "stability"]
    );
    if cfg!(feature = "cuda") {
        assert_eq!(check(&["--gpu"])?.studies, ["phase"]);
        assert_eq!(
            check(&["investigation", "--require-gpu"])?.studies,
            ["period-law"]
        );
    }
    assert!(root.path().read_dir()?.next().is_none());
    Ok(())
}
