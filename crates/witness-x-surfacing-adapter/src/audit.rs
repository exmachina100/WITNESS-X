//! Deterministic sampled audit of corresponding native spline spans.
//! Samples are evidence, not a global continuity or deviation certificate.
use super::*;

const MAX_STATIONS_PER_SEGMENT: usize = 8192;
const MAX_REQUEST_STATIONS: usize = 65536;
const MAX_REQUEST_CONTROL_VISITS: usize = 32_000_000;
const FRACTION_RESOLUTION: f64 = 4. * f64::EPSILON;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Side {
    Before,
    Exact,
    After,
}
#[derive(Clone, Copy, Debug)]
pub(super) struct Station {
    pub fraction: f64,
    pub side: Side,
}

/// Native affine correspondence, including reversed intervals.
#[derive(Clone, Copy)]
pub(super) struct SpanMap<'a> {
    pub axis: &'a Axis,
    pub span: [f64; 2],
}
impl SpanMap<'_> {
    fn fraction(&self, t: f64) -> f64 {
        if t == self.span[0] {
            0.
        } else if t == self.span[1] {
            1.
        } else {
            (t - self.span[0]) / (self.span[1] - self.span[0])
        }
    }
    fn interior_knots(&self) -> impl Iterator<Item = f64> + '_ {
        self.axis
            .knots()
            .iter()
            .copied()
            .filter(|t| *t > self.span[0].min(self.span[1]) && *t < self.span[0].max(self.span[1]))
    }
    /// For knot stations, snap to exact native parameter first, then take
    /// adjacent representable sample on the requested correspondence side.
    /// Domain/segment endpoints are sampled inward only.
    pub fn parameter(self, s: Station) -> f64 {
        let f = s.fraction;
        let mut t = interp(self.span, f);
        if f > 0. && f < 1. {
            if let Some(k) = self
                .interior_knots()
                .find(|k| (self.fraction(*k) - f).abs() <= FRACTION_RESOLUTION)
            {
                t = k;
            }
        }
        if s.side != Side::Exact {
            let upward = (s.side == Side::After) == (self.span[1] > self.span[0]);
            let stepped = if upward { t.next_up() } else { t.next_down() };
            if stepped >= self.span[0].min(self.span[1])
                && stepped <= self.span[0].max(self.span[1])
            {
                t = stepped;
            }
        }
        t
    }
    /// Spline evaluators choose native right derivatives at an interior
    /// knot. Reversed correspondences must instead compare the same
    /// physical side. Preserve exact position samples separately; select
    /// inward or forward fraction side for derivative samples at knots.
    pub fn parameter_for_jet(self, s: Station, order: usize) -> f64 {
        let t = self.parameter(s);
        if order == 0 || s.side != Side::Exact {
            return t;
        }
        let domain = self.axis.domain();
        if t > domain[0] && t < domain[1] && self.axis.knots().contains(&t) {
            let side = if s.fraction == 1. {
                Side::Before
            } else {
                Side::After
            };
            return self.parameter(Station {
                fraction: s.fraction,
                side,
            });
        }
        t
    }
}
pub(super) fn grid_axis(s: &Surface, side: GridSide) -> &Axis {
    match side {
        GridSide::UMin | GridSide::UMax => s.axes().1,
        _ => s.axes().0,
    }
}

/// Uniform stations retained for backward comparability plus every native
/// knot span in every affine correspondence. Per-span refinement is bounded
/// deterministically by quality and the maximum active spline degree; this
/// is not an adaptive residual certificate.
pub(super) fn stations(maps: &[SpanMap<'_>], quality: Quality) -> Result<Vec<Station>, Failure> {
    stations_with_cuts(maps, quality, &[])
}

pub(super) fn stations_with_cuts(
    maps: &[SpanMap<'_>],
    quality: Quality,
    extra: &[f64],
) -> Result<Vec<Station>, Failure> {
    if maps.is_empty()
        || maps.iter().any(|m| {
            m.span[0] == m.span[1]
                || m.span
                    .iter()
                    .any(|x| !x.is_finite() || *x < m.axis.domain()[0] || *x > m.axis.domain()[1])
        })
    {
        return Err(Failure::invalid("audit native correspondence span"));
    }
    let mut cuts = vec![0., 1.];
    cuts.extend(
        extra
            .iter()
            .copied()
            .filter(|f| f.is_finite() && *f > 0. && *f < 1.),
    );
    for m in maps {
        let mut f = m
            .interior_knots()
            .map(|k| m.fraction(k))
            .collect::<Vec<_>>();
        f.sort_by(f64::total_cmp);
        f.dedup();
        // Refuse if distinct native breakpoints cannot be reliably separated
        // in the normalized correspondence. Repeated identical knots are OK.
        if f.first().is_some_and(|x| *x <= FRACTION_RESOLUTION)
            || f.last().is_some_and(|x| 1. - *x <= FRACTION_RESOLUTION)
            || f.windows(2)
                .any(|w| w[1] - w[0] <= 2. * FRACTION_RESOLUTION)
        {
            return Err(Failure::invalid(
                "sampled audit native knot correspondence below floating-point resolution",
            ));
        }
        cuts.extend(f);
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let degree = maps.iter().map(|m| m.axis.degree()).max().unwrap_or(1);
    let per_span = match quality {
        Quality::Auto => degree.max(4),
        Quality::High => (2 * degree).max(8),
        Quality::Max => (4 * degree).max(16),
    };
    let estimate = quality.stations() + cuts.len() * 3 + (cuts.len() - 1) * (per_span - 1);
    if estimate > MAX_STATIONS_PER_SEGMENT {
        return Err(Failure::invalid(
            "sampled audit segment station budget exceeded",
        ));
    }
    let mut fs = (0..quality.stations())
        .map(|i| i as f64 / (quality.stations() - 1) as f64)
        .collect::<Vec<_>>();
    for w in cuts.windows(2) {
        for i in 1..per_span {
            fs.push(interp([w[0], w[1]], i as f64 / per_span as f64));
        }
    }
    fs.extend_from_slice(&cuts);
    fs.sort_by(f64::total_cmp);
    fs.dedup();
    let mut out = Vec::with_capacity(estimate);
    for f in fs {
        if cuts.binary_search_by(|v| v.total_cmp(&f)).is_ok() && f > 0. {
            out.push(Station {
                fraction: f,
                side: Side::Before,
            });
        }
        out.push(Station {
            fraction: f,
            side: Side::Exact,
        });
        if cuts.binary_search_by(|v| v.total_cmp(&f)).is_ok() && f < 1. {
            out.push(Station {
                fraction: f,
                side: Side::After,
            });
        }
    }
    Ok(out)
}
/// Additional samples around intersections of a pcurve and its support's
/// internal knot lines. Single rational linear spans are solved directly;
/// admitted single-span Beziers use the native bounded root isolation.
/// Other/tangent/unresolved crossings are explicitly marked incomplete.
pub(super) fn trim_support_cuts(c: &UvCurve, s: &Surface, map: SpanMap<'_>) -> (Vec<f64>, bool) {
    let mut extra = vec![];
    let mut complete = true;
    let [lo, hi] = c.axis().domain();
    for (d, axis) in [s.axes().0, s.axes().1].into_iter().enumerate() {
        let dom = axis.domain();
        let mut knots = axis
            .knots()
            .iter()
            .copied()
            .filter(|k| *k > dom[0] && *k < dom[1])
            .collect::<Vec<_>>();
        knots.dedup();
        let min = c.poles().iter().map(|p| p[d]).fold(f64::INFINITY, f64::min);
        let max = c
            .poles()
            .iter()
            .map(|p| p[d])
            .fold(f64::NEG_INFINITY, f64::max);
        if min != max && knots.iter().any(|k| *k == min || *k == max) && c.poles().len() > 2 {
            complete = false;
        }
        for k in knots.into_iter().filter(|k| *k > min && *k < max) {
            if c.poles().len() == 2 && c.axis().degree() == 1 {
                let a = c.weights()[0] * (c.poles()[0][d] - k);
                let b = c.weights()[1] * (c.poles()[1][d] - k);
                let f = a / (a - b);
                let t = interp([lo, hi], f);
                let q = map.fraction(t);
                if q > 0. && q < 1. {
                    extra.push(q);
                }
            } else {
                let (a, b) = if d == 0 {
                    ([k, 0.], [k, 1.])
                } else {
                    ([0., k], [1., k])
                };
                match c.isolate_bezier_line_crossings(a, b) {
                    Ok(brackets) => {
                        for bracket in brackets {
                            for f in [bracket[0], interp(bracket, 0.5), bracket[1]] {
                                let q = map.fraction(interp([lo, hi], f));
                                if q > 0. && q < 1. {
                                    extra.push(q);
                                }
                            }
                        }
                    }
                    Err(_) => complete = false,
                }
            }
        }
    }
    (extra, complete)
}

#[derive(Default)]
pub(super) struct AuditBudget {
    stations: usize,
    control_visits: usize,
}
impl AuditBudget {
    pub fn consume(&mut self, n: usize, controls: usize) -> Result<(), Failure> {
        self.stations = self.stations.saturating_add(n);
        self.control_visits = self
            .control_visits
            .saturating_add(n.saturating_mul(controls));
        if self.stations > MAX_REQUEST_STATIONS || self.control_visits > MAX_REQUEST_CONTROL_VISITS
        {
            return Err(Failure::invalid(
                "sampled audit request complexity budget exceeded",
            ));
        }
        Ok(())
    }
}

/// Evaluate the bounded base stations. Where normalized measured residuals
/// approach a hard threshold or vary substantially, bisect exact-sample
/// intervals at most twice. A missed sample is never reported as certified.
pub(super) fn run(
    stations: Vec<Station>,
    budget: &mut AuditBudget,
    controls: usize,
    mut inspect: impl FnMut(Station) -> Result<f64, Failure>,
) -> Result<(), Failure> {
    budget.consume(stations.len(), controls)?;
    let mut exact = Vec::new();
    for s in stations {
        let r = inspect(s)?;
        if !r.is_finite() {
            return Err(Failure::kernel("nonfinite audit metric"));
        }
        if s.side == Side::Exact {
            exact.push((s.fraction, r));
        }
    }
    fn refine(
        a: (f64, f64),
        b: (f64, f64),
        depth: usize,
        budget: &mut AuditBudget,
        controls: usize,
        inspect: &mut impl FnMut(Station) -> Result<f64, Failure>,
    ) -> Result<(), Failure> {
        if depth == 0 || a.1.max(b.1) > 1. || (a.1.max(b.1) < 0.25 && (a.1 - b.1).abs() < 0.1) {
            return Ok(());
        }
        let mid = interp([a.0, b.0], 0.5);
        if mid == a.0 || mid == b.0 {
            return Ok(());
        }
        budget.consume(1, controls)?;
        let r = inspect(Station {
            fraction: mid,
            side: Side::Exact,
        })?;
        if !r.is_finite() {
            return Err(Failure::kernel("nonfinite adaptive audit metric"));
        }
        refine(a, (mid, r), depth - 1, budget, controls, inspect)?;
        refine((mid, r), b, depth - 1, budget, controls, inspect)
    }
    for w in exact.windows(2) {
        refine(w[0], w[1], 2, budget, controls, &mut inspect)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn old_uniform_misses_narrow_native_span_and_one_sided_derivatives() {
        let axis = Axis::new(1, vec![0., 0., 0.501, 0.502, 0.503, 1., 1.]).unwrap();
        let c = IsoCurve::new(
            axis.clone(),
            vec![
                [0., 0., 0.],
                [0.501, 0., 0.],
                [0.502, 0.01, 0.],
                [0.503, 0., 0.],
                [1., 0., 0.],
            ],
            vec![1.; 5],
        )
        .unwrap();
        let old = (0..33)
            .map(|i| c.jet_ordered(i as f64 / 32., 0).unwrap()[0][1].abs())
            .fold(0., f64::max);
        assert_eq!(old, 0.);
        let map = SpanMap {
            axis: &axis,
            span: [0., 1.],
        };
        let samples = stations(&[map], Quality::Auto).unwrap();
        let new = samples
            .iter()
            .map(|s| c.jet_ordered(map.parameter(*s), 0).unwrap()[0][1].abs())
            .fold(0., f64::max);
        assert!((new - 0.01).abs() < 1e-12);
        let at = samples
            .iter()
            .filter(|s| s.fraction == 0.502)
            .map(|s| (s.side, c.jet_ordered(map.parameter(*s), 1).unwrap()[1][1]))
            .collect::<Vec<_>>();
        assert!(at.iter().any(|(s, d)| *s == Side::Before && *d > 9.));
        assert!(at.iter().any(|(s, d)| *s == Side::After && *d < -9.));
        let reversed = SpanMap {
            axis: &axis,
            span: [1., 0.],
        };
        let rev = stations(&[reversed], Quality::Auto).unwrap();
        let peak = rev
            .iter()
            .filter(|s| s.fraction == 1. - 0.502)
            .map(|s| {
                (
                    s.side,
                    c.jet_ordered(reversed.parameter(*s), 1).unwrap()[1][1],
                )
            })
            .collect::<Vec<_>>();
        assert!(peak.iter().any(|(s, d)| *s == Side::Before && *d < -9.));
        assert!(peak.iter().any(|(s, d)| *s == Side::After && *d > 9.));
    }
    #[test]
    fn budget_refuses_complexity_without_partial_evidence() {
        let mut budget = AuditBudget::default();
        assert!(budget.consume(100, 1000).is_ok());
        assert!(budget.consume(10000, 10000).is_err());
        let axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let map = SpanMap {
            axis: &axis,
            span: [0., 1.],
        };
        assert!(
            stations(&[map], Quality::Max).unwrap().len()
                > stations(&[map], Quality::Auto).unwrap().len()
        );
    }
    #[test]
    fn actual_degree_and_span_budget_refusal_and_residual_refinement() {
        let degree = 12;
        let mut knots = vec![0.; degree + 1];
        knots.extend((1..244).map(|i| i as f64 / 244.));
        knots.extend(vec![1.; degree + 1]);
        let axis = Axis::new(degree, knots).unwrap();
        let map = SpanMap {
            axis: &axis,
            span: [0., 1.],
        };
        assert!(stations(&[map], Quality::Max).is_err());
        let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let plan = stations(
            &[SpanMap {
                axis: &a,
                span: [0., 1.],
            }],
            Quality::Auto,
        )
        .unwrap();
        let baseline = plan.len();
        let mut budget = AuditBudget::default();
        let mut measured = 0;
        run(plan, &mut budget, 2, |s| {
            measured += 1;
            Ok(0.4 + 0.1 * s.fraction)
        })
        .unwrap();
        assert!(measured > baseline);
    }
    #[test]
    fn rational_linear_trim_crosses_native_support_knot() {
        let axis = Axis::new(1, vec![0., 0., 0.6, 1., 1.]).unwrap();
        let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let support = Surface::new(
            axis,
            v,
            vec![
                [0., 0., 0.],
                [0.6, 0., 0.],
                [1., 0., 0.],
                [0., 1., 0.],
                [0.6, 1., 0.],
                [1., 1., 0.],
            ],
            vec![1.; 6],
        )
        .unwrap();
        let a = Axis::new(1, vec![2., 2., 7., 7.]).unwrap();
        let trim = UvCurve::new(a, vec![[0., 0.2], [1., 0.8]], vec![1., 2.]).unwrap();
        let map = SpanMap {
            axis: trim.axis(),
            span: [7., 2.],
        };
        let (cuts, complete) = trim_support_cuts(&trim, &support, map);
        assert!(complete);
        assert_eq!(cuts.len(), 1);
        let t = map.parameter(Station {
            fraction: cuts[0],
            side: Side::Exact,
        });
        assert!((trim.jet(t).unwrap()[0][0] - 0.6).abs() < 1e-12);
    }
}
