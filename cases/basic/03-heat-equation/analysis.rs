//! Interpret completed measurements across the study.
use crate::common::*;

pub fn analyze(rows: &[Data]) -> Analysis {
    let law = |cap: Input| {
        power(
            rows.iter()
                .filter(|r| r["q"] <= cap)
                .map(|r| (r["q"], r["rate"])),
        )
    };
    let first = &rows[0];
    let signal = if rows.len() == 3
        && rows
            .iter()
            .all(|r| r["h"] == first["h"] && r["q"] == first["q"] && r["dx"] == first["dx"])
    {
        (
            "Cooling",
            "Time",
            "Contrast",
            rows.iter()
                .map(|r| (format!("D = {:.6}", r["D"]), r.curves["signal"].clone()))
                .collect(),
        )
    } else {
        trace(
            first,
            "signal",
            "Time",
            if first["q"] == 0. {
                "Variance"
            } else {
                "Contrast"
            },
        )
    };
    Ok((
        json!({"dynamic_exponent":law(10.),"low_q_exponent":law(1.3),"diffusivity":rows.iter().map(|r|r["D"]).collect::<Vec<_>>()}),
        [
            signal,
            trace(
                first,
                "temperature step 0",
                "Position",
                "Initial temperature",
            ),
        ],
    ))
}
