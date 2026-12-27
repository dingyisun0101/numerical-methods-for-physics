//! Interpret completed measurements across the study.
use crate::common::*;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let empty = rows.iter().filter(|r| r["height"] == 0.);
    let p = empty
        .clone()
        .next()
        .and_then(|r| power(r.curves["energy ladder"].iter().take(4).copied()));
    let width = power(empty.map(|r| (r["length"], r["energy_1"])));
    Ok((
        json!({"mode_exponent":p,"length_exponent":width,"period_ratio":r["measured_period"]/r["predicted_period"]}),
        [
            (
                "Stationary states",
                "Position",
                "Amplitude",
                vec![
                    ("Even".into(), r.curves["eigenfunction 0"].clone()),
                    ("Odd".into(), r.curves["eigenfunction 1"].clone()),
                ],
            ),
            trace(r, "left probability", "Time", "Probability"),
        ],
    ))
}
