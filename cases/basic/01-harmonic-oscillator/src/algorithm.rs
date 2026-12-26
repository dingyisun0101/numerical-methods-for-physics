// The integrators differ only in which velocity drives the drift.
fn advance(state: Phase, p: &Dynamics) -> Phase {
    let displacement = state.position - p.origin;
    let acceleration = p.spring.force(displacement) / p.mass;
    let velocity = state.velocity + p.step * acceleration;
    let drift = match p.method {
        Method::Forward => state.velocity,
        Method::Symplectic => velocity,
    };
    let position = state.position + p.step * drift;
    Phase { position, velocity }
}
