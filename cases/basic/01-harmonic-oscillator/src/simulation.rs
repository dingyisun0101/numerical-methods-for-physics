//! Mutable, width-specific Wishbone state and portable restart records.
use crate::{Equation, Method, Parameters, Result, Sample};
use physics_numerics::{Binary, Execution, Precision, convert};
use wishbone::prelude::*;

type Quantity<R> = Scalar<Real, <R as Binary>::D>;
struct State<R: Binary> {
    origin: Quantity<R>,
    position: Quantity<R>,
    velocity: Quantity<R>,
    stiffness: Quantity<R>,
    mass: Quantity<R>,
    step: Quantity<R>,
    gpu: bool,
}

include!("algorithm.rs");

impl<R: Binary> State<R> {
    fn new(p: Parameters, gpu: bool) -> Result<Self> {
        let origin: R = match p.equation {
            Equation::Anchored { rest_length } => convert("rest_length", rest_length)?,
            Equation::Displacement => R::zero(),
        };
        let position = origin + convert::<R>("amplitude", p.amplitude)?;
        if !position.is_finite() || position == origin {
            return Err("oscillator scales are unresolved in this precision".into());
        }
        Ok(Self {
            gpu,
            origin: origin.scalar(),
            position: position.scalar(),
            velocity: R::zero().scalar(),
            stiffness: convert::<R>("stiffness", p.stiffness)?.scalar(),
            mass: convert::<R>("mass", p.mass)?.scalar(),
            step: convert::<R>("step", p.step)?.scalar(),
        })
    }
    fn coordinates(&self, relative: bool) -> [f64; 2] {
        let x = R::read(self.position);
        let q = if relative {
            x - R::read(self.origin)
        } else {
            x
        };
        [q.into(), R::read(self.velocity).into()]
    }
    fn load(&mut self, xy: [f64; 2]) -> Result<()> {
        self.position = convert::<R>("position", xy[0])?.scalar();
        self.velocity = convert::<R>("velocity", xy[1])?.scalar();
        if self.coordinates(false) != xy {
            return Err("inexact restart state".into());
        }
        Ok(())
    }
}

enum Orbit {
    Single(State<f32>),
    Double(State<f64>),
}

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Checkpoint {
    revision: u32,
    parameters: Parameters,
    precision: Precision,
    iteration: u64,
    // Store absolute position so rounding a relative displacement cannot alter the next kick.
    coordinates: [f64; 2],
}

pub struct Oscillator {
    parameters: Parameters,
    iteration: u64,
    orbit: Orbit,
}

impl Oscillator {
    pub fn start(parameters: Parameters, ctx: &Execution) -> Result<Self> {
        parameters.validate()?;
        let orbit = match ctx.precision {
            Precision::Single => Orbit::Single(State::new(parameters, ctx.require_gpu)?),
            Precision::Double => Orbit::Double(State::new(parameters, ctx.require_gpu)?),
        };
        Ok(Self {
            parameters,
            iteration: 0,
            orbit,
        })
    }
    pub fn iteration(&self) -> u64 {
        self.iteration
    }
    pub fn advance(&mut self) -> Result<()> {
        let next = self
            .iteration
            .checked_add(1)
            .ok_or("step counter exhausted")?;
        self.parameters.check_separation(next)?;
        match &mut self.orbit {
            Orbit::Single(state) => state.advance(self.parameters.method)?,
            Orbit::Double(state) => state.advance(self.parameters.method)?,
        }
        self.iteration = next;
        Ok(())
    }
    pub fn sample(&self) -> Result<Sample> {
        let [q, v] = match &self.orbit {
            Orbit::Single(state) => state.coordinates(true),
            Orbit::Double(state) => state.coordinates(true),
        };
        let energy = self.parameters.energy(q, v);
        let time = self.iteration as f64 * self.parameters.step;
        if !time.is_finite() || !energy.is_finite() {
            return Err("non-finite time or oscillator energy".into());
        }
        Ok(Sample { time, q, v, energy })
    }
    pub fn checkpoint(&self) -> Result<Vec<u8>> {
        let (precision, coordinates) = match &self.orbit {
            Orbit::Single(state) => (Precision::Single, state.coordinates(false)),
            Orbit::Double(state) => (Precision::Double, state.coordinates(false)),
        };
        Ok(serde_json::to_vec(&Checkpoint {
            revision: 3,
            parameters: self.parameters,
            precision,
            iteration: self.iteration,
            coordinates,
        })?)
    }
    pub fn restore(p: Parameters, ctx: &Execution, bytes: &[u8]) -> Result<Self> {
        let saved: Checkpoint = serde_json::from_slice(bytes)?;
        if saved.revision != 3 || saved.parameters != p || saved.precision != ctx.precision {
            return Err("incompatible oscillator checkpoint".into());
        }
        let mut restored = Self::start(p, ctx)?;
        p.check_separation(saved.iteration)?;
        match &mut restored.orbit {
            Orbit::Single(state) => state.load(saved.coordinates)?,
            Orbit::Double(state) => state.load(saved.coordinates)?,
        };
        restored.iteration = saved.iteration;
        restored.sample()?;
        Ok(restored)
    }
}
