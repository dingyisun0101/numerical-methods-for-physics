//! Interpret completed measurements across the study.
use crate::common::*;

pub fn analyze(rows: &[Data]) -> Analysis {
    let r = &rows[0];
    Ok((
        json!({"replicates":replicates(rows,&["density","target_temperature","N","step","cutoff","steps"],&["pressure","kinetic_temperature","D_msd","D_gk","late_power"]),"interpretation":"finite-window estimates"}),
        [
            trace(r, "radial distribution", "Distance", "g(r)"),
            trace(r, "MSD", "Lag", "Mean squared displacement"),
        ],
    ))
}
