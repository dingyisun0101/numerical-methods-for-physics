//! Model-linked Workflow runner and application entry point.
mod backend;
mod charts;
mod launch;
mod oscillator;
mod plot;
mod report;
mod results;
mod studies;

use scientific_workflow::UnitResult;
use std::path::Path;

fn main() -> UnitResult {
    let args: Vec<_> = std::env::args().skip(1).collect();
    // Standalone analysis processes do not receive a simulation task grant.
    if matches!(
        args.first().map(String::as_str),
        Some(
            "--analyze-oscillator"
                | "--analyze-study"
                | "--brownian-displacement"
                | "--brownian-velocity"
        )
    ) {
        wishbone::prelude::Runtime::DEFAULT.start()?;
    }
    match args.first().map(String::as_str) {
        Some("--analyze-oscillator") => report::analyze(),
        Some("--brownian-displacement") => {
            studies::brownian_estimate(physics_models::brownian_motion::late_diffusion)
        }
        Some("--brownian-velocity") => {
            studies::brownian_estimate(physics_models::brownian_motion::short_diffusion)
        }
        Some("--analyze-study") => studies::analyze(),
        Some(command) if command.starts_with("--workflow-") => {
            Ok(scientific_workflow::run(Path::new("."))?)
        }
        Some("devices") if args.len() == 1 => backend::devices(),
        None | Some("--help" | "-h") => {
            println!("{}", launch::HELP);
            Ok(())
        }
        _ => launch::execute(&args),
    }
}
