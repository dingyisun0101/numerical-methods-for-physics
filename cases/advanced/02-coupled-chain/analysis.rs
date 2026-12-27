//! Interpret completed measurements across the study.
use crate::common::*;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = rows.last().unwrap();
    Ok((
        json!({"sound_speed":r["sound_speed"],"group_velocity":r["group_velocity"],"reference_speed":1.0}),
        [
            (
                "Dispersion",
                "Wave number",
                "Angular frequency",
                ["analytic", "spectral peak", "dispersion", "eigenfrequency"]
                    .map(|k| (k.to_owned(), r.curves[k].clone()))
                    .to_vec(),
            ),
            trace(r, "density of states", "Angular frequency", "Density"),
        ],
    ))
}
