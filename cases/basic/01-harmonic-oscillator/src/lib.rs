//! One-dimensional oscillator. Workflow is deliberately absent from the numerical API.
pub mod analysis;
mod model;
mod state;
pub use model::{Equation, Method, Parameters, Sample};
pub use staged_physics::math::execution::StateCheckpoint;
pub use state::Oscillator;

/// Failures from invalid physical settings, analysis or a staged numerical operation.
pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;
