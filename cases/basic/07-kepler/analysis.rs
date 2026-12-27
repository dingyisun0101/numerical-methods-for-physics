//! Interpret completed measurements across the study.
use crate::common::*;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let p = power(
        rows.iter()
            .filter(|r| r.values.contains_key("period") && r["verlet"] == 1.)
            .map(|r| (r["measured_axis"], r["period"])),
    );
    Ok((
        json!({"period_axis_exponent":p,"reference":1.5}),
        [
            trace(r, "orbit", "x", "y"),
            trace(r, "specific energy", "Time", "Specific energy"),
        ],
    ))
}
