//! Split propagation with a periodic discrete Laplacian and a rectangular barrier.
use crate::common::*;
use staged_math::spectral::{
    self,
    Operation::{Forward, Inverse, Multiply},
};

inputs! {
    n: usize,
    dx: Real,
    step: Real,
    steps: usize,
    k: Real,
    sigma: Real,
    width: Real,
    height: Real,
}
impl Settings {
    pub fn validate(&self) -> Result<()> {
        require(
            self.n >= 128
                && self.n.is_multiple_of(2)
                && self.n as Input * self.dx >= 192.
                && self.k > 0.
                && self.k * self.dx < PI
                && self.step > 0.
                && self.steps >= 40
                && self.width >= 0.
                && self.height >= 0.
                && self.sigma > 0.,
            "invalid scattering grid",
        )
    }
}

// The same algorithm is compiled for each representation supported by the suite.
real_module! {
    mod simulation {
        use super::super::*;
        type Complex = crate::common::Complex<Real>;
        type Data = crate::common::Measurements<Real>;
        const TAU: Real = crate::common::TAU as Real;
        include!("algorithm.rs");
    }
}

/// Prepare the study once, then export completed diagnostics for analysis.
pub async fn solve(
    s: &Settings,
    seed: u64,
    ctx: &dyn Executor,
    progress: impl AsyncFnMut(),
) -> Result<Data> {
    specialize!(ctx.manifest(), simulation, |fields, model| {
        let parameters = s.resolve()?;
        model::solve(fields, &parameters, seed, ctx, progress)
            .await?
            .export()
    })
}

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
        let mut widths: Vec<_> = rows.iter().map(|a| a["sigma"]).collect();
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
        let predicted = -2. * (2. * (r["height"] - r["energy"]).max(0.)).sqrt();
        (
            json!({"log_transmission_fit":fit(&opaque),"points":opaque.len(),"monochromatic_slope":predicted}),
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
