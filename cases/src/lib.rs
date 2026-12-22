//! Numerical initial-value problems, stationary solves and estimators, independent of Workflow.
mod common;
pub use common::{Analysis, Chart, Data, Result};
#[path = "../06-brownian-motion/model.rs"]
pub mod brownian_motion;
#[path = "../09-capacitor/model.rs"]
pub mod capacitor;
#[path = "../02-coupled-chain/model.rs"]
pub mod coupled_chain;
#[path = "../03-heat-equation/model.rs"]
pub mod heat_equation;
#[path = "../08-ising/model.rs"]
pub mod ising;
#[path = "../07-kepler/model.rs"]
pub mod kepler;
#[path = "../10-lennard-jones/model.rs"]
pub mod lennard_jones;
#[path = "../04-quantum-tunneling/model.rs"]
pub mod quantum_tunneling;
#[path = "../05-quantum-wells/model.rs"]
pub mod quantum_wells;
