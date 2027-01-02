//! Numerical initial-value problems, stationary solves and estimators, independent of Workflow.
mod common;
mod wave;
pub use common::{Analysis, Chart, Data, OBSERVATION_BATCH, Result};
pub use physics_numerics::{Execution, Precision};
#[path = "../advanced/06-brownian-motion/model.rs"]
pub mod brownian_motion;
#[path = "../basic/09-capacitor/model.rs"]
pub mod capacitor;
#[path = "../advanced/02-coupled-chain/model.rs"]
pub mod coupled_chain;
#[path = "../basic/03-heat-equation/model.rs"]
pub mod heat_equation;
#[path = "../advanced/08-ising/model.rs"]
pub mod ising;
#[path = "../basic/07-kepler/model.rs"]
pub mod kepler;
#[path = "../advanced/10-lennard-jones/model.rs"]
pub mod lennard_jones;
#[path = "../advanced/04-quantum-tunneling/model.rs"]
pub mod quantum_tunneling;
#[path = "../basic/05-quantum-wells/model.rs"]
pub mod quantum_wells;

#[test]
fn oversized_counts_fail_validation_before_solving() -> Result<()> {
    use serde_json::{from_value, json};
    let chain: coupled_chain::Settings = from_value(json!({
        "n":16, "step":0.1, "steps":usize::MAX, "stride":usize::MAX
    }))?;
    assert!(chain.validate().is_err());
    let spins: ising::Settings = from_value(json!({
        "n":4, "temperature":2., "field":0., "warmup":usize::MAX,
        "sweeps":64, "replica":0, "exact":false
    }))?;
    assert!(spins.validate().is_err());
    let fluid: lennard_jones::Settings = from_value(json!({
        "cells":4, "density":0.7, "temperature":1., "cutoff":1.5,
        "step":0.01, "warmup":0, "steps":usize::MAX, "replica":0
    }))?;
    assert!(fluid.validate().is_err());
    Ok(())
}
