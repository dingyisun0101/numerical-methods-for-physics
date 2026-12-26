//! A model requests a run on the caller's admitted resources. The standalone
//! implementation also lets numerical tests exercise exactly the same program.
use crate::Result;
use staged_math::compute::{ExecutionContext, Inputs, Program, Run};

/// Retain the numerical state on its owner thread through observations.
pub trait Evolution {
    fn advance(&mut self, steps: u64) -> Result<()>;
    fn state(&self) -> &Run;
}

/// Bind a fully declared numerical program, with no scheduling or persistence.
pub trait Executor {
    fn start(&self, program: &Program, inputs: &Inputs) -> Result<Box<dyn Evolution>>;
}

impl Executor for ExecutionContext {
    fn start(&self, program: &Program, inputs: &Inputs) -> Result<Box<dyn Evolution>> {
        Ok(Box::new(program.prepare(self)?.instantiate(inputs)?))
    }
}
impl Evolution for Run {
    fn advance(&mut self, steps: u64) -> Result<()> {
        Ok(self.execute_steps(steps)?)
    }
    fn state(&self) -> &Run {
        self
    }
}

/// Finish a block of physical work and return control once to the caller.
/// There is no timer, worker or external event. The next poll can continue
/// immediately, and dropping the future discards the uncommitted solve.
pub(crate) async fn boundary() {
    use std::{future::poll_fn, task::Poll};
    let mut returned = false;
    poll_fn(move |cx| {
        if returned {
            return Poll::Ready(());
        }
        returned = true;
        cx.waker().wake_by_ref();
        Poll::Pending
    })
    .await
}
