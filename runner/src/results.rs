//! Build a portable report from the verified, exported studies. No numerical refits.
use scientific_workflow::UnitResult;
use serde_json::{Value, json};
use std::{fmt::Write, fs, path::Path};

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

// Select estimates by meaning. A missing estimate stays null, including failed fits.
fn estimates(s: &Value) -> Vec<(String, Value)> {
    let study = s["study"].as_str().unwrap_or_default();
    let f = &s["fits"];
    let m = &s["series"][0]["metrics"];
    let mut rows = vec![];
    let mut add = |label: &str, value: &Value| rows.push((label.to_string(), value.clone()));
    if let Some(count) = f.get("unmet_cg_targets") {
        add("CG runs above requested residual", count);
    }
    // Give the full range across settings, never an arbitrary sweep member.
    let range = |key: &str| {
        let mut values = s["series"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|r| r["metrics"][key].as_f64());
        let first = values.next()?;
        Some(values.fold((first, first), |(lo, hi), v| (lo.min(v), hi.max(v))))
    };
    let diagnostics: &[(&str, &str)] = match study {
        "stability" => &[("max_energy_ratio", "Peak energy ratio")],
        "resolution" => &[
            ("frequency_bin", "Frequency bin width"),
            ("sound_speed", "Sound speed"),
        ],
        "cooling" | "grid" => &[
            ("D", "Diffusivity"),
            ("mean_drift", "Mean temperature drift"),
        ],
        "distance" | "refinement" => &[
            ("T", "Transmitted probability"),
            ("plateau_change", "Plateau change"),
        ],
        "free" | "free-spectrum" => &[
            ("phase_error", "Wave function error"),
            ("norm_error", "Probability error"),
        ],
        "refine" | "splitting" => &[
            ("gap", "Energy splitting"),
            ("measured_period", "Transfer period"),
        ],
        "step-bias" => &[
            ("D_msd", "MSD diffusion estimate"),
            ("D_gk", "Green–Kubo diffusion estimate"),
        ],
        "integrators" => &[
            ("energy_error", "Peak specific energy error"),
            ("reversal_error", "Reversal error"),
        ],
        "magnet" | "small-chains" => &[
            ("abs_m", "Mean absolute magnetization"),
            ("binder", "Binder cumulant"),
        ],
        "liquid" => &[
            ("pressure", "Pressure"),
            ("coordination", "First shell coordination"),
        ],
        "conservation" => &[
            (
                "energy_max_drift_per_particle",
                "Peak energy drift per particle",
            ),
            ("momentum", "Total momentum norm"),
        ],
        "mesh" | "enclosure" | "uniform" => &[
            ("C_charge", "Capacitance from charge"),
            ("C_energy", "Capacitance from energy"),
        ],
        "harmonic" => &[("reference_error", "Maximum potential error")],
        _ => &[],
    };
    for &(key, label) in diagnostics {
        match range(key) {
            Some((lo, hi)) if lo != hi => {
                add(&format!("{label} (minimum)"), &json!(lo));
                add(&format!("{label} (maximum)"), &json!(hi));
            }
            Some((v, _)) => add(label, &json!(v)),
            None => add(label, &Value::Null),
        }
    }
    match study {
        "period-law" | "convergence" => {
            for fit in f.as_array().into_iter().flatten() {
                let method = fit["method"].as_str().unwrap_or_default();
                if study == "convergence" {
                    add(&format!("{method} order"), &fit["order"]);
                } else {
                    for key in ["mass_exponent", "stiffness_exponent"] {
                        add(&format!("{method} h={} {key}", fit["step"]), &fit[key]);
                    }
                }
            }
        }
        "phase" => {
            for row in s["series"].as_array().into_iter().flatten() {
                let conditions = &row["conditions"];
                if let Some(steps) = conditions["restart"].get("verified_steps") {
                    let method = conditions["parameters"]["method"]
                        .as_str()
                        .unwrap_or_default();
                    add(&format!("{method} verified restart steps"), steps);
                }
            }
        }
        "pulse" if m["pulse_origins"].is_number() => {
            add("Pulse origins", &m["pulse_origins"]);
            add("Maximum translation error", &m["translation_error"]);
        }
        "alternating" if m["field_error"].is_number() => {
            for row in s["series"].as_array().into_iter().flatten() {
                let ratio = &row["parameters"]["ratio"];
                add(
                    &format!("Field error at ratio {ratio}"),
                    &row["metrics"]["field_error"],
                );
                add(
                    &format!("One-step multiplier at ratio {ratio}"),
                    &row["metrics"]["one_step"],
                );
            }
        }
        "enumeration" if m["checked_energy_levels"].is_number() => {
            add(
                "Energy levels checked per temperature",
                &m["checked_energy_levels"],
            );
        }
        "scattering" => {
            for k in ["T", "R", "B", "norm_error"] {
                add(k, &m[k]);
            }
        }
        "attenuation" => add(
            "Slope of log transmission",
            &f["log_transmission_fit"]["slope"],
        ),
        "resonances" => {
            add(
                "Number of sampled transmission peaks",
                &json!(f["sampled_maxima"].as_array().map(Vec::len)),
            );
            for v in f["sampled_maxima"].as_array().into_iter().flatten() {
                add(
                    &format!("Sampled peak energy σ={}", v["sigma"]),
                    &v["energy"],
                );
            }
        }
        "spreading" => {
            for v in s["series"].as_array().into_iter().flatten() {
                add(
                    &format!("Diffusivity L={}", v["parameters"]["length"]),
                    &v["metrics"]["D"],
                );
            }
        }
        "transfer" => {
            for k in ["gap", "measured_period", "predicted_period"] {
                add(k, &m[k]);
            }
        }
        "crossover" => {
            for k in ["D_msd", "D_msd_late", "D_gk", "D_gk_reintegrated", "tau"] {
                if m[k].is_number() {
                    add(k, &m[k]);
                }
            }
        }
        "ellipse" => {
            for k in ["mu", "measured_e", "area_rate_error"] {
                add(k, &m[k]);
            }
        }
        "fringing" => {
            for k in ["C_charge", "C_energy", "fringe_excess"] {
                add(k, &m[k]);
            }
        }
        "field" => {
            add(
                "Number of bracketed field fits",
                &json!(f["bracketed_field_fits"].as_array().map(Vec::len)),
            );
            for r in f["bracketed_field_fits"].as_array().into_iter().flatten() {
                add(
                    &format!("Effective δ at T={} L={}", r["T"], r["size"]),
                    &r["delta"],
                );
            }
        }
        "equation-of-state" | "transport" => {
            for r in f["replicates"].as_array().into_iter().flatten() {
                let keys: &[&str] = if study == "transport" {
                    &["D_msd", "D_gk"]
                } else {
                    &["pressure"]
                };
                for &key in keys {
                    let id = format!(
                        "{key} N={} ρ={} T₀={}",
                        r["N"], r["density"], r["target_temperature"]
                    );
                    add(&id, &r[key]["mean"]);
                    if r[key]["se"].is_number() {
                        add(&format!("{id} SE"), &r[key]["se"]);
                    }
                }
            }
        }
        _ => {
            let keys: &[&str] = match study {
                "dispersion" => &["sound_speed", "group_velocity"],
                "relaxation" => &["dynamic_exponent", "low_q_exponent"],
                "box" => &["mode_exponent", "length_exponent"],
                "diffusion" => &["mean_D_ratio"],
                "periods" => &["period_axis_exponent"],
                "scaling" => &["Tc", "nu", "beta", "gamma", "eta", "alpha_effective"],
                "spacing" => &["log_slope"],
                _ => &[],
            };
            for &k in keys {
                add(k, &f[k]);
                if f["jackknife_se"][k].is_number() {
                    add(&format!("{k} jackknife SE"), &f["jackknife_se"][k]);
                }
            }
        }
    }
    rows
}
pub(crate) fn write(folder: &Path, summaries: &[Value]) -> UnitResult {
    let first = summaries
        .first()
        .ok_or("no processed study summaries in the Workflow archive")?;
    let model = first["model"].as_str().unwrap_or("harmonic-oscillator");
    let title = escape(model);
    let objective = &first["objective"];
    let question = escape(objective["question"].as_str().unwrap_or(""));
    let profile = escape(objective["profile"].as_str().unwrap_or("archived"));
    let scope = if objective["study_only"].is_string() {
        "single study"
    } else {
        "campaign"
    };
    let mut html = format!(
        r#"<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{title} | Results</title>
<style>body{{max-width:68rem;padding:2vw;margin:auto;font:17px/1.55 system-ui;color:#162f45}}a{{color:#066968}}img{{width:100%}}td,th{{border-bottom:1px solid #d6e3e8;text-align:left;padding:.25rem 1rem}}td:last-child{{text-align:right;font-variant-numeric:tabular-nums}}h2{{border-top:2px solid #147779;padding-top:1rem}}table{{border-collapse:collapse}}nav{{display:flex;flex-wrap:wrap;gap:1em}}@media print{{section{{break-inside:avoid}}}}</style>
<h1>{title}</h1><p><strong>{question}</strong></p><p>{profile} {scope} · Run {} · <a href="answers.json">Numerical results</a></p>
<p>Estimates use the model’s reduced units. SE denotes standard error. Check the controls and fit diagnostics in the linked summaries before interpreting finite-size estimates.</p>
<table><thead><tr><th>Study</th><th>Estimate</th><th>Value</th></tr></thead><tbody>"#,
        escape(&folder.file_name().unwrap_or_default().to_string_lossy())
    );
    let table = html.find("<table>").expect("report table");
    let mut displayed = false;
    let mut details = String::new();
    let mut numbers = json!({});
    for s in summaries {
        let id = s
            .get("product")
            .unwrap_or(&s["study"])
            .as_str()
            .filter(|id| super::launch::slug(id))
            .ok_or("invalid study identifier")?;
        let mut links = String::new();
        for (file, label) in [
            ("summary.json", "Summary and fits"),
            ("metrics.csv", "Measurements"),
            ("samples.csv", "Samples"),
            ("figure.svg", "Plot"),
        ] {
            let name = format!("{id}-{file}");
            if !folder.join(&name).is_file() {
                return Err(format!("Missing {name}").into());
            }
            write!(links, r#"<a href="{name}">{label}</a>"#)?;
        }
        let values = estimates(s);
        let precision = match s["precision"].as_str() {
            Some(width @ ("f32" | "f64")) => width,
            _ => return Err(format!("Missing or unknown execution precision in {id}").into()),
        };
        let design = &s["design"];
        let mut conventions = String::new();
        if let Some(question) = design["question"].as_str() {
            write!(conventions, "<p>{}</p>", escape(question))?;
        }
        if let Some(measurements) = design["quantities"].as_object() {
            for (key, v) in measurements {
                write!(
                    conventions,
                    "<p><b>{}</b> ({}) · {}</p>",
                    escape(key),
                    escape(v["unit"].as_str().unwrap_or("")),
                    escape(v["estimator"].as_str().unwrap_or(""))
                )?;
            }
        }
        let unresolved: Vec<_> = s["series"]
            .as_array()
            .into_iter()
            .flatten()
            .enumerate()
            .filter(|(_, r)| r["unresolved"].as_object().is_some_and(|v| !v.is_empty()))
            .map(|(i, r)| json!({"series":i,"reasons":r["unresolved"]}))
            .collect();
        if !unresolved.is_empty() {
            write!(
                conventions,
                "<p>{} trajectories have unresolved measurements. See the summary for reasons.</p>",
                unresolved.len()
            )?;
        }
        numbers[id] = json!({"design":design,"unresolved":unresolved,"precision":precision,"estimates":values.iter().cloned().collect::<serde_json::Map<_,_>>(),"execution":s["execution"]});
        for (label, v) in values {
            displayed = true;
            let display = v.as_f64().map_or_else(
                || "unresolved".to_string(),
                |x| {
                    if x != 0. && x.abs() < 1e-5 {
                        format!("{x:.5e}")
                    } else {
                        format!("{x:.7}")
                    }
                },
            );
            println!("{id}  {label}  {display}");
            write!(
                html,
                r##"<tr><td><a href="#{id}">{id}</a></td><td>{}</td><td>{display}</td></tr>"##,
                escape(&label)
            )?;
        }
        write!(
            details,
            r#"<section><h2 id="{id}">{id}</h2>{conventions}<nav>{links}</nav>
<p>{precision} · {} trajectories · {} confirmed GPU stages</p><img src="{id}-figure.svg" alt="{id} results"></section>"#,
            s["execution"]["trajectories"].as_u64().unwrap_or(0),
            s["execution"]["gpu_steps"].as_u64().unwrap_or(0)
        )?;
    }
    if displayed {
        html.push_str("</tbody></table>");
    } else {
        html.truncate(table);
        html.push_str("<p>See the measurements and summary for the individual trajectories.</p>");
    }
    html.push_str(&details);
    html.push_str("</html>");
    fs::write(
        folder.join("answers.json"),
        serde_json::to_vec_pretty(&json!({"objective":objective,"model":model,"studies":numbers}))?,
    )?;
    fs::write(folder.join("index.html"), html)?;
    println!("Open {}", folder.join("index.html").display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn replicate_products_keep_their_own_estimates_and_plot_links() -> UnitResult {
        let tmp = tempfile::tempdir()?;
        let mut summaries = Vec::new();
        for seed in [11, 22, 33] {
            let product = format!("crossover-{seed}");
            for ext in ["samples.csv", "metrics.csv", "summary.json", "figure.svg"] {
                fs::write(tmp.path().join(format!("{product}-{ext}")), "test")?;
            }
            summaries.push(
                json!({"precision":"f32","study":"crossover","product":product,"model":"brownian-motion",
                "series":[{"seed":seed,"metrics":{"D_msd_late":seed as f64/10.}}]}),
            );
        }
        write(tmp.path(), &summaries)?;
        let result: Value = serde_json::from_slice(&fs::read(tmp.path().join("answers.json"))?)?;
        let html = fs::read_to_string(tmp.path().join("index.html"))?;
        for seed in [11, 22, 33] {
            let product = format!("crossover-{seed}");
            assert_eq!(
                result["studies"][&product]["estimates"]["D_msd_late"],
                seed as f64 / 10.
            );
            assert_eq!(result["studies"][&product]["precision"], "f32");
            assert!(html.contains("f32 · "));
            assert!(html.contains(&format!("{product}-figure.svg")));
        }
        Ok(())
    }

    #[test]
    fn report_links_the_export_and_keeps_unresolved_fits() -> UnitResult {
        let tmp = tempfile::tempdir()?;
        let folder = tmp.path();
        let study = json!({"precision":"f64","study":"scaling","model":"ising",
            "objective":{"question":"Is T < 3?","profile":"quick"},
            "fits":{"Tc":2.26916789, "beta":null, "jackknife_se":{"Tc":0.01}},
            "execution":{"trajectories":140, "gpu_steps":0}});
        assert!(write(folder, std::slice::from_ref(&study)).is_err());
        for ext in ["samples.csv", "metrics.csv", "summary.json", "figure.svg"] {
            fs::write(folder.join(format!("scaling-{ext}")), "test")?;
        }
        write(folder, &[study])?;
        let html = fs::read_to_string(folder.join("index.html"))?;
        for part in [
            "scaling-samples.csv",
            "scaling-metrics.csv",
            "scaling-figure.svg",
            "scaling-summary.json",
            "Is T &lt; 3?",
            "unresolved",
            "140 trajectories",
        ] {
            assert!(html.contains(part), "{part}");
        }
        let result: Value = serde_json::from_slice(&fs::read(folder.join("answers.json"))?)?;
        let values = &result["studies"]["scaling"]["estimates"];
        assert_eq!(values["Tc"], 2.26916789);
        assert_eq!(values["Tc jackknife SE"], 0.01);
        assert_eq!(values.get("beta"), Some(&Value::Null));
        Ok(())
    }
}
