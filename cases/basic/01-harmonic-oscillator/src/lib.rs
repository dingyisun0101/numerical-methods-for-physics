//! One-dimensional oscillator. Workflow is deliberately absent from the numerical API.
pub mod analysis;
mod model;
mod simulation;
pub use model::{Equation, Method, Parameters, Reporting, Sample};
pub use physics_numerics::{Execution, Precision};
pub use simulation::Oscillator;

/// Failures from invalid physical settings, analysis or a Wishbone operation.
pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;
