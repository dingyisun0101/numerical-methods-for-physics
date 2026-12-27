//! Interpret completed measurements across the study.
use crate::common::*;

/// A resolution sweep holds the physical wave number fixed.
#[derive(Clone, Copy, PartialEq)]
pub enum Comparison {
    ModeScan,
    Methods,
    Profile,
}

pub fn analyze(rows: &[Data], comparison: Comparison) -> Analysis {
    let law = |cap: Input| {
        if comparison != Comparison::ModeScan {
            return None;
        }
        power(
            rows.iter()
                .filter_map(|r| Some((*r.values.get("q")?, *r.values.get("rate")?)))
                .filter(|&(q, _)| q <= cap),
        )
    };
    let first = &rows[0];
    let signal = if comparison == Comparison::Methods {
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
            if !first.values.contains_key("q") {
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
