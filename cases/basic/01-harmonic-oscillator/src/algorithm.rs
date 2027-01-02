// The integrators differ only in which velocity drives the drift.
impl<R: Binary> State<R> {
    fn advance(&mut self, method: Method) -> Result<()> {
        let displacement = (&self.position)
            .result_in(NEW_OBJ)
            .scalar_subtraction(&self.origin)?
            .finish();
        let force = (&self.stiffness)
            .result_in(NEW_OBJ)
            .execute_on(if self.gpu {
                wishbone::runtime::Execution::Gpu
            } else {
                wishbone::runtime::Execution::Cpu
            })
            .scalar_multiplication(&displacement)?
            .finish();
        let kick = (&force)
            .result_in(NEW_OBJ)
            .scalar_division(&self.mass)?
            .scalar_multiplication(&self.step)?
            .finish();
        let velocity = (&self.velocity)
            .result_in(NEW_OBJ)
            .scalar_subtraction(&kick)?
            .finish();
        let drift = match method {
            Method::Forward => self.velocity,
            Method::Symplectic => velocity,
        };
        let position = (&self.step)
            .result_in(NEW_OBJ)
            .scalar_multiplication(&drift)?
            .scalar_addition(&self.position)?
            .finish();
        if !position.is_finite() || !velocity.is_finite() {
            return Err("nonfinite oscillator state".into());
        }
        self.position = position;
        self.velocity = velocity;
        Ok(())
    }
}
