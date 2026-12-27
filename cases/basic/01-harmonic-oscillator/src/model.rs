//! Physical quantities in consistent mass, length and time units.
use crate::Result;
use serde::{Deserialize, Serialize};

/// Authored inputs and serialized observations use a common interchange type.
pub type Reporting = f64;
pub(crate) fn report(value: impl Into<Reporting>) -> Reporting {
    value.into()
}

/// Forward Euler uses the old velocity. Symplectic Euler kicks before drifting.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    /// Position and velocity read the same starting state.
    Forward,
    /// Advance velocity before position.
    Symplectic,
}

/// Choose the geometry explicitly. Only signed displacement is valid through zero separation.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Equation {
    /// Moving point to the right of a fixed origin.
    Anchored {
        /// Positive equilibrium separation.
        rest_length: Reporting,
    },
    /// Linear oscillator in signed coordinates for stability scans.
    Displacement,
}

staged_physics::compute::parameters! {
    /// Initial velocity is zero in both geometries.
    #[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
    #[serde(deny_unknown_fields)]
    pub struct Parameters {
        /// Moving mass.
        pub mass: Real,
        /// Spring constant in mass per time squared.
        pub stiffness: Real,
        /// Initial positive offset from equilibrium.
        pub amplitude: Real,
        /// Physical time per transition.
        pub step: Real,
        /// Which discrete update to compare.
        pub method: Method,
        /// Coordinates and force policy.
        pub equation: Equation,
    }
}

impl Parameters {
    /// Validate without allocating numerical state or initializing the backend.
    pub fn validate(self) -> Result<()> {
        let positive = |v: Reporting| v.is_finite() && v > 0.;
        if ![
            self.mass,
            self.stiffness,
            self.step,
            self.amplitude,
            1. / self.mass,
            self.stiffness / self.mass,
            self.step * self.omega(),
            self.energy(self.amplitude, 0.),
        ]
        .into_iter()
        .all(positive)
        {
            return Err("positive, representable oscillator scales and energy required".into());
        }
        if let Equation::Anchored { rest_length: l } = self.equation {
            if !positive(l) || !positive(l + self.amplitude) || l + self.amplitude == l {
                return Err("unresolvable anchor geometry".into());
            }
            self.check_separation(0)?;
        }
        Ok(())
    }

    /// Conservative orbit envelope. Avoid entering the radial law's tiny-distance
    /// exclusion or changing spring direction during a deliberately unstable run.
    pub(crate) fn check_separation(self, iteration: u64) -> Result<()> {
        if let Equation::Anchored { rest_length: l } = self.equation {
            let r = self.step * self.omega();
            let bound = self.amplitude
                * match self.method {
                    Method::Forward => (0.5 * iteration as Reporting * (r * r).ln_1p()).exp(),
                    // From the invariant q² + (v/ω)² - h q v, minimized over v at fixed q.
                    Method::Symplectic => 1. / (1. - 0.25 * r * r).sqrt(),
                };
            if !bound.is_finite() || l - bound <= Reporting::EPSILON.sqrt() {
                return Err(
                    "trajectory can reach the anchor; use signed displacement for stability scans"
                        .into(),
                );
            }
        }
        Ok(())
    }

    /// Natural angular frequency in radians per time.
    pub fn omega(self) -> Reporting {
        (self.stiffness / self.mass).sqrt()
    }

    /// Mechanical energy relative to equilibrium.
    pub fn energy(self, q: Reporting, v: Reporting) -> Reporting {
        0.5 * (self.mass * v * v + self.stiffness * q * q)
    }

    /// Independent continuous solution for the zero-velocity initial condition.
    pub fn exact(self, t: Reporting) -> (Reporting, Reporting) {
        let (sin, cos) = (self.omega() * t).sin_cos();
        (self.amplitude * cos, -self.amplitude * self.omega() * sin)
    }
}

/// Measured trajectory. Iteration is carried separately by Workflow.
#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
pub struct Sample {
    /// Physical time, measured from initialization.
    pub time: Reporting,
    /// Signed displacement from equilibrium.
    pub q: Reporting,
    /// Signed velocity.
    pub v: Reporting,
    /// Mechanical energy.
    pub energy: Reporting,
}
