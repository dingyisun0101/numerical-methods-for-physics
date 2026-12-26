//! Numerical initial-value problems, stationary solves and estimators, independent of Workflow.
mod common;
#[cfg(feature = "cuda")]
mod cuda;
pub mod execution;
pub use common::{Analysis, Chart, Data, Result};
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
