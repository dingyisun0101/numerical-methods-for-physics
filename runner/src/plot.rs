//! Two-panel, dependency-free SVG figures. Data and units are supplied by the study.
use scientific_workflow::UnitResult;
use std::fmt::Write;

pub type Points = Vec<(f64, f64)>;
pub struct Curve {
    pub label: String,
    pub color: &'static str,
    pub points: Points,
    pub markers: bool,
}
pub struct Panel {
    pub title: &'static str,
    pub x: &'static str,
    pub y: &'static str,
    pub lines: Vec<Curve>,
    pub guide: Option<f64>,
    /// Use identical coordinate scales in phase space.
    pub equal_scale: bool,
}

fn bounds(values: impl Iterator<Item = f64>) -> (f64, f64) {
    let (min, max) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
        (lo.min(x), hi.max(x))
    });
    // Avoid magnifying roundoff into visible fluctuations of a constant observable.
    let pad = if max - min <= 1e-10 * max.abs().max(min.abs()) {
        0.05 * max.abs().max(1.)
    } else {
        0.045 * (max - min)
    };
    (min - pad, max + pad)
}

fn ticks(low: f64, high: f64) -> Vec<(f64, String)> {
    let raw = (high - low) / 5.;
    let base = 10f64.powf(raw.log10().floor());
    let step = [1., 2., 2.5, 5., 10.]
        .into_iter()
        .find(|n| n * base >= raw)
        .unwrap_or(10.)
        * base;
    let first = (low / step).ceil();
    (0..=5)
        .map(|i| (first + f64::from(i)) * step)
        .take_while(|v| *v <= high)
        .map(|v| {
            let mut label = if v == 0. {
                "0".into()
            } else if step < 1e-6
                || high.abs().max(low.abs()) >= 1e4
                || high.abs().max(low.abs()) < 0.001
            {
                // Resolve adjacent ticks even if the curve varies around a large offset.
                let precision =
                    (1.0 + v.abs().log10().floor() - step.log10().floor()).clamp(2., 15.) as usize;
                format!("{v:.precision$e}")
            } else {
                let precision = (1. - step.log10().floor()).max(0.) as usize;
                format!("{v:.precision$}")
            };
            if label.contains('.') && !label.contains('e') {
                label = label.trim_end_matches('0').trim_end_matches('.').into();
            }
            (v, label)
        })
        .collect()
}

/// Labels are literals or formatted numbers. Fail before writing a plot with missing or invalid values.
pub fn figure(title: &str, subtitle: &str, panels: [Panel; 2]) -> UnitResult<String> {
    let mut svg = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1240 628" width="1240" height="628" role="img">
<title>{title}</title><desc>{subtitle}</desc>
<rect width="1240" height="628" fill="#f6f8fc"/>
<g font-family="DejaVu Sans,sans-serif" fill="#152643">
<text x="42" y="54" font-weight="bold" font-size="30">{title}</text>
<text x="43" y="87" font-size="17" fill="#455775">{subtitle}</text>"##
    );
    for (index, panel) in panels.iter().enumerate() {
        if panel.lines.is_empty()
            || panel.lines.iter().any(|c| {
                c.points.is_empty()
                    || c.points
                        .iter()
                        .any(|(x, y)| !x.is_finite() || !y.is_finite())
            })
        {
            return Err("missing or invalid plot data".into());
        }
        let (x0, x1) = bounds(
            panel
                .lines
                .iter()
                .flat_map(|c| c.points.iter().map(|p| p.0)),
        );
        let (y0, y1) = bounds(
            panel
                .lines
                .iter()
                .flat_map(|c| c.points.iter().map(|p| p.1)),
        );
        let (x0, x1, y0, y1) = if panel.equal_scale {
            let unit = ((x1 - x0) / 438.).max((y1 - y0) / 290.);
            let (cx, cy) = ((x0 + x1) / 2., (y0 + y1) / 2.);
            (
                cx - 219. * unit,
                cx + 219. * unit,
                cy - 145. * unit,
                cy + 145. * unit,
            )
        } else {
            (x0, x1, y0, y1)
        };
        let x = |value: f64| 112. + 438. * (value - x0) / (x1 - x0);
        let y = |value: f64| 410. - 290. * (value - y0) / (y1 - y0);
        writeln!(
            svg,
            r##"<g transform="translate({} 116)" font-size="14">
<rect width="586" height="483" rx="16" fill="white" stroke="#dce4f0"/>
<text x="24" y="38" font-size="20" font-weight="bold">{}</text>
<text x="333" y="465" text-anchor="middle" font-size="16">{}</text>
<text transform="translate(24 265) rotate(-90)" text-anchor="middle" font-size="16">{}</text>"##,
            24 + 606 * index,
            panel.title,
            panel.x,
            panel.y
        )?;
        for (v, label) in ticks(x0, x1) {
            let px = x(v);
            writeln!(
                svg,
                r##"<path d="M{px} 120V410" stroke="#e2e7f0"/>
<text x="{px}" y="433" text-anchor="middle">{label}</text>"##
            )?;
        }
        for (v, label) in ticks(y0, y1) {
            let py = y(v);
            writeln!(
                svg,
                r##"<path d="M112 {py}H550" stroke="#e2e7f0"/>
<text x="102" y="{py}" dy="5" text-anchor="end">{label}</text>"##
            )?;
        }
        if let Some(v) = panel.guide.filter(|g| *g >= x0 && *g <= x1) {
            writeln!(
                svg,
                r##"<path d="M{} 120V410" stroke="#68738b" stroke-dasharray="5 5" stroke-width="2"/>"##,
                x(v)
            )?;
        }
        for (i, curve) in panel.lines.iter().enumerate() {
            let color = curve.color;
            let columns = if panel.lines.len() > 4 { 3 } else { 2 };
            let legend_x = 25 + (i % columns) * (555 / columns);
            let legend_y = 66 + (i / columns) * 25;
            writeln!(
                svg,
                r#"<g transform="translate({legend_x} {legend_y})"><path d="M0 0h24" stroke="{color}" stroke-width="3"/><text x="32" y="5">{}</text></g>"#,
                curve.label
            )?;
            write!(
                svg,
                r#"<polyline fill="none" stroke="{color}" stroke-linejoin="round" stroke-width="2.3" points=""#
            )?;
            for &(a, b) in &curve.points {
                write!(svg, "{:.2},{:.2} ", x(a), y(b))?;
            }
            writeln!(svg, "\"/>")?;
            if curve.markers {
                for &(a, b) in &curve.points {
                    writeln!(
                        svg,
                        r#"<circle cx="{:.2}" cy="{:.2}" r="4" fill="{color}" stroke="white"/>"#,
                        x(a),
                        y(b)
                    )?;
                }
            }
        }
        svg.push_str("</g>\n");
    }
    svg.push_str("</g></svg>\n");
    Ok(svg)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn nearby_energy_ticks_have_distinct_labels() {
        let labels = ticks(-0.50002, -0.49961);
        assert!(labels.len() >= 3);
        assert!(labels.windows(2).all(|w| w[0].1 != w[1].1));
    }
    #[test]
    fn roundoff_cannot_fill_the_energy_axis() {
        let (low, high) = bounds([1., 1. + f64::EPSILON].into_iter());
        assert!(low < 0.99 && high > 1.01);
        let labels = ticks(low, high);
        assert!(labels.len() >= 3);
        assert!(labels.windows(2).all(|pair| pair[0].1 != pair[1].1));
    }
}
