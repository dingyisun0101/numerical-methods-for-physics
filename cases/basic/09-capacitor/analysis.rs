//! Interpret completed measurements across the study.
use crate::common::*;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    let slope = if r.values.contains_key("C_charge") {
        power(rows.iter().map(|r| (r["gap"], r["C_charge"])))
    } else {
        power(rows.iter().map(|r| (r["dx"], r["reference_error"])))
    };
    Ok((
        json!({"log_slope":slope,"preconditioner":"none","unmet_cg_targets":rows.iter().filter(|r|!r.flags["target_met"]).count()}),
        [
            trace(r, "axis potential", "Height", "Potential"),
            trace(r, "residual", "CG iteration", "Residual norm"),
        ],
    ))
}
