//! Interpret completed measurements across the study.
use crate::common::*;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let opaque: Points = rows
        .iter()
        .filter(|r| {
            r["width"] >= 1.5
                && r["energy"] < r["height"]
                && r["T"] > 1e-10
                && r["incident_above_barrier"] < 0.1 * r["T"]
                && r["plateau_change"] < 0.05 * r["T"]
        })
        .map(|r| (r["width"], r["T"].ln()))
        .collect();
    let energy_scan = rows.iter().any(|a| a["energy"] != r["energy"]);
    let transmission = if energy_scan {
        let mut widths: Samples<_> = rows.iter().map(|a| a["sigma"]).collect();
        widths.sort_by(Input::total_cmp);
        widths.dedup();
        let mut peaks = vec![];
        let mut lines = vec![];
        for width in widths {
            let mut group: Vec<_> = rows.iter().filter(|a| a["sigma"] == width).collect();
            group.sort_by(|a, b| a["energy"].total_cmp(&b["energy"]));
            for w in group.windows(3) {
                if w[1]["T"] > w[0]["T"] && w[1]["T"] > w[2]["T"] {
                    peaks.push(json!({"sigma":width,"energy":w[1]["energy"],"T":w[1]["T"],"bracket":[w[0]["energy"],w[2]["energy"]]}));
                }
            }
            for (label, key) in [("Packet", "T"), ("Continuum", "continuum_average")] {
                lines.push((
                    format!("{label} sigma = {width}"),
                    group.iter().map(|a| (a["energy"], a[key])).collect(),
                ));
            }
        }
        (
            json!({"sampled_maxima":peaks}),
            ("Transmission", "Incident energy", "Probability", lines),
        )
    } else {
        let predicted =
            (r["height"] > r["energy"]).then(|| -2. * (2. * (r["height"] - r["energy"])).sqrt());
        (
            json!({"log_transmission_fit":report_fit(fit(&opaque)),"points":opaque.len(),"monochromatic_slope":predicted}),
            (
                "Transmission",
                "Barrier width",
                "Probability",
                vec![
                    ("Packet".into(), series(rows, "width", "T")),
                    (
                        "Continuum average".into(),
                        series(rows, "width", "continuum_average"),
                    ),
                ],
            ),
        )
    };
    Ok((
        transmission.0,
        [
            (
                "Scattering",
                "Time",
                "Probability",
                ["R", "B", "T"]
                    .map(|k| (k.to_owned(), r.curves[k].clone()))
                    .to_vec(),
            ),
            transmission.1,
        ],
    ))
}
