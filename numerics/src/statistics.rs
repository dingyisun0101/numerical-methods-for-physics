//! Wishbone estimates and regressions on ordered scientific observations.
use super::{Binary, Result, vector};
use wishbone::{
    analysis::{Estimate, Integral, Regression},
    prelude::*,
};

#[derive(Clone, Debug)]
pub struct Fit<R> {
    pub count: usize,
    pub slope: R,
    pub intercept: R,
    pub rms: R,
    pub range: (R, R),
}

fn estimate<R: Binary>(values: &[R], kind: Estimate<R::D>) -> Result<R> {
    Ok(R::read(
        (&vector(values)?)
            .result_in(NEW_OBJ)
            .estimate(kind)?
            .finish(),
    ))
}
pub fn mean<R: Binary>(values: &[R]) -> Option<R> {
    estimate(values, Estimate::Mean).ok()
}
pub fn standard_error<R: Binary>(values: &[R]) -> Option<R> {
    estimate(values, Estimate::StandardError).ok()
}
pub fn jackknife_error<R: Binary>(values: &[R]) -> Option<R> {
    estimate(values, Estimate::JackknifeError).ok()
}
pub fn correlation_time<R: Binary>(values: &[R], until: usize, window: R) -> Option<R> {
    // A saturated lattice has no measurable correlation time.
    if until <= 1 || !varies(values) {
        return None;
    }
    estimate(values, Estimate::CorrelationTime(until, window.scalar())).ok()
}
fn varies<R: Binary>(values: &[R]) -> bool {
    values.windows(2).any(|pair| pair[0] != pair[1])
}
fn fit<R: Binary>(data: impl Iterator<Item = (R, R)>, form: Regression) -> Result<Fit<R>> {
    let (x, y): (Vec<_>, Vec<_>) = data.unzip();
    // Small lattices can have fewer than two usable correlation distances.
    // Skip an unresolved optional fit before recording a failed operation.
    if !varies(&x) {
        return Err("at least two distinct predictors are required".into());
    }
    let fit = (&vector(&y)?)
        .result_in(NEW_OBJ)
        .least_squares_fit(&vector(&x)?, form)?
        .finish();
    Ok(Fit {
        count: fit.count,
        slope: R::read(fit.slope),
        intercept: R::read(fit.intercept),
        rms: R::read(fit.rms),
        range: (R::read(fit.range.0), R::read(fit.range.1)),
    })
}
pub fn linear_fit<R: Binary>(pairs: &[(R, R)]) -> Result<Fit<R>> {
    fit(pairs.iter().copied(), Regression::Linear)
}
pub fn power_fit<R: Binary>(pairs: impl Iterator<Item = (R, R)>) -> Result<Fit<R>> {
    fit(pairs, Regression::Power)
}
fn integral<R: Binary>(data: &[(R, R)], rule: Integral<R::D>) -> Result<R> {
    let (x, y): (Vec<_>, Vec<_>) = data.iter().copied().unzip();
    Ok(R::read(
        (&vector(&y)?)
            .result_in(NEW_OBJ)
            .trajectory_integral(&vector(&x)?, rule)?
            .finish(),
    ))
}
pub fn trapezoid<R: Binary>(data: &[(R, R)]) -> Result<R> {
    integral(data, Integral::Trapezoid)
}
pub fn crossing_period<R: Binary>(data: &[(R, R)], level: R) -> Result<R> {
    integral(data, Integral::CrossingPeriod(level.scalar()))
}
