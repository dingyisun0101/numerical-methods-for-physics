//! Interpret completed measurements across the study.
use crate::common::*;

pub fn analyze(rows: &[Data], vary_axis: bool) -> Analysis {
    let r = &rows[0];
    let eligible = || {
        rows.iter()
            .filter(|r| r.values.contains_key("period") && r.flags["verlet"])
    };
    let mut axes = eligible().map(|r| r["axis"]);
    let p = if vary_axis && axes.next().is_some_and(|a| axes.any(|b| b != a)) {
        power(eligible().map(|r| (r["measured_axis"], r["period"])))
    } else {
        None
    };
    Ok((
        json!({"period_axis_exponent":p,"reference":1.5}),
        [
            trace(r, "orbit", "x", "y"),
            trace(r, "specific energy", "Time", "Specific energy"),
        ],
    ))
}
