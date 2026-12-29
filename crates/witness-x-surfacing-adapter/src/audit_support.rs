//! Exact native Bezier knot extraction and bounded original-support knot
//! event isolation. Event classification is distinct from sample quality.
use super::audit::{Side, SpanMap, Station};
use super::*;
use witness_x::refine::{bezier_cells, restrict_surface};
const MAX_PIECES: usize = 64;
const MAX_WORK: usize = 4096;
const FRACTION_EPS: f64 = 8. * f64::EPSILON;
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SupportKnotAxis {
    U,
    V,
}
impl SupportKnotAxis {
    pub(super) fn index(self) -> usize {
        if self == Self::U {
            0
        } else {
            1
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SupportKnotSide {
    Lower,
    Upper,
}
impl SupportKnotSide {
    pub(super) fn from_sign(x: f64) -> Option<Self> {
        if x < 0. {
            Some(Self::Lower)
        } else if x > 0. {
            Some(Self::Upper)
        } else {
            None
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SupportKnotEventKind {
    Crossing,
    EndpointContact,
    Tangent,
    Coincident,
    Unresolved,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SupportKnotUnresolvedReason {
    Extraction,
    Budget,
    NearEndpoint,
    EndpointAndInterior,
    Isolation,
    OriginalBracketMismatch,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SupportKnotEvent {
    pub axis: SupportKnotAxis,
    pub knot: f64,
    /// Increasing original native pcurve parameter bracket; equal endpoints
    /// designate an exact representable contact. Coincidence/unresolved
    /// intervals are not reported as isolated roots.
    pub native_bracket: [f64; 2],
    /// Exact representable event sample, when available. A verified strict
    /// interior sign bracket is retained even in this case.
    pub exact_native_parameter: Option<f64>,
    pub kind: SupportKnotEventKind,
    /// Actual retained support-coordinate sides in correspondence traversal.
    pub before: Option<SupportKnotSide>,
    pub after: Option<SupportKnotSide>,
    pub unresolved_reason: Option<SupportKnotUnresolvedReason>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "location", rename_all = "snake_case", deny_unknown_fields)]
pub enum SupportKnotLocation {
    OutputTrim {
        patch: usize,
        arc: usize,
    },
    OriginalNeighbor {
        face_id: String,
        ring: usize,
        arc: usize,
    },
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SupportKnotEvidence {
    pub source: SupportKnotLocation,
    /// Explicit retained-region side used on a coincident original trim.
    pub selected_coincident_side: Option<SupportKnotSide>,
    pub event: SupportKnotEvent,
}
#[derive(Default)]
pub(super) struct SupportAudit {
    pub cuts: Vec<f64>,
    pub events: Vec<SupportKnotEvent>,
    pub complete: bool,
}
fn selected_pieces(c: &UvCurve, map: SpanMap<'_>) -> Result<Vec<UvCurve>, witness_x::Error> {
    let [lo, hi] = if map.span[0] < map.span[1] {
        map.span
    } else {
        [map.span[1], map.span[0]]
    };
    let p: Vec<_> = c.poles().iter().map(|q| [q[0], q[1], 0.]).collect();
    let strip = Surface::new(
        c.axis().clone(),
        Axis::new(1, vec![0., 0., 1., 1.])?,
        p.iter().chain(&p).copied().collect(),
        c.weights().iter().chain(c.weights()).copied().collect(),
    )?;
    let restricted = restrict_surface(&strip, [[lo, hi], [0., 1.]])?;
    let pieces = bezier_cells(&restricted)?;
    if pieces.len() > MAX_PIECES {
        return Err(witness_x::Error::InvalidInput);
    }
    pieces
        .iter()
        .map(|s| {
            let a = s.axes().0;
            let n = a.pole_count();
            UvCurve::new(
                a.clone(),
                s.poles()[..n].iter().map(|p| [p[0], p[1]]).collect(),
                s.weights()[..n].to_vec(),
            )
        })
        .collect()
}
fn fraction(map: SpanMap<'_>, t: f64) -> f64 {
    if t == map.span[0] {
        0.
    } else if t == map.span[1] {
        1.
    } else {
        (t - map.span[0]) / (map.span[1] - map.span[0])
    }
}
fn sides(
    map: SpanMap<'_>,
    lo: Option<SupportKnotSide>,
    hi: Option<SupportKnotSide>,
) -> (Option<SupportKnotSide>, Option<SupportKnotSide>) {
    if map.span[0] < map.span[1] {
        (lo, hi)
    } else {
        (hi, lo)
    }
}
fn add(a: &mut SupportAudit, map: SpanMap<'_>, event: SupportKnotEvent) {
    if event.kind == SupportKnotEventKind::Unresolved {
        a.complete = false;
    }
    for t in [
        event.native_bracket[0],
        interp(event.native_bracket, 0.5),
        event.native_bracket[1],
    ] {
        let f = fraction(map, t);
        if f.is_finite() && 0. < f && f < 1. {
            a.cuts.push(f);
        }
    }
    if let Some(t) = event.exact_native_parameter {
        let f = fraction(map, t);
        if 0. < f && f < 1. {
            a.cuts.push(f);
        }
    }
    a.events.push(event);
}
fn unresolved(
    a: &mut SupportAudit,
    map: SpanMap<'_>,
    axis: SupportKnotAxis,
    knot: f64,
    span: [f64; 2],
    reason: SupportKnotUnresolvedReason,
) {
    add(
        a,
        map,
        SupportKnotEvent {
            axis,
            knot,
            native_bracket: span,
            exact_native_parameter: None,
            kind: SupportKnotEventKind::Unresolved,
            before: None,
            after: None,
            unresolved_reason: Some(reason),
        },
    );
}
fn event(
    axis: SupportKnotAxis,
    knot: f64,
    span: [f64; 2],
    kind: SupportKnotEventKind,
    before: Option<SupportKnotSide>,
    after: Option<SupportKnotSide>,
) -> SupportKnotEvent {
    SupportKnotEvent {
        axis,
        knot,
        native_bracket: span,
        exact_native_parameter: (span[0] == span[1]).then_some(span[0]),
        kind,
        before,
        after,
        unresolved_reason: None,
    }
}
fn signed(c: &UvCurve, t: f64, d: usize, k: f64) -> Option<f64> {
    c.jet(t).ok().map(|j| j[0][d] - k).filter(|x| x.is_finite())
}
fn margin(piece: &UvCurve, d: usize, k: f64) -> f64 {
    64. * f64::EPSILON
        * piece
            .poles()
            .iter()
            .map(|p| p[d].abs().max(k.abs()))
            .fold(1., f64::max)
}
#[derive(Clone, Copy)]
struct Contact {
    t: f64,
    lower: Option<SupportKnotSide>,
    upper: Option<SupportKnotSide>,
    lower_tangent: bool,
    upper_tangent: bool,
}
fn contact(contacts: &mut Vec<Contact>, t: f64, start: bool, side: SupportKnotSide, tangent: bool) {
    let index = contacts.iter().position(|c| c.t == t).unwrap_or_else(|| {
        contacts.push(Contact {
            t,
            lower: None,
            upper: None,
            lower_tangent: false,
            upper_tangent: false,
        });
        contacts.len() - 1
    });
    let c = &mut contacts[index];
    if start {
        c.upper = Some(side);
        c.upper_tangent = tangent;
    } else {
        c.lower = Some(side);
        c.lower_tangent = tangent;
    }
}
// Admitted exact quadratic double-root contact. The split control hulls
// must certify the same strict sign on both open sides. Near-zero or more
// general tangencies remain typed unresolved rather than an invented root.
fn quadratic_tangent(
    piece: &UvCurve,
    c: &UvCurve,
    d: usize,
    k: f64,
) -> Option<(f64, SupportKnotSide)> {
    if piece.axis().degree() != 2 {
        return None;
    }
    let h: Vec<_> = piece
        .poles()
        .iter()
        .zip(piece.weights())
        .map(|(p, w)| w * (p[d] - k))
        .collect();
    let a = h[0] - 2. * h[1] + h[2];
    let b = 2. * (h[1] - h[0]);
    if a == 0. || b * b - 4. * a * h[0] != 0. {
        return None;
    }
    let f = -b / (2. * a);
    if !(0. ..1.).contains(&f) || f == 0. {
        return None;
    }
    let t = interp(piece.axis().domain(), f);
    if signed(c, t, d, k)? != 0. {
        return None;
    }
    let (l, r) = piece.split_bezier(t).ok()?;
    let side = SupportKnotSide::from_sign(l.poles()[0][d] - k)?;
    if l.poles().last()?[d] != k || r.poles()[0][d] != k {
        return None;
    }
    if l.poles()[..2]
        .iter()
        .chain(&r.poles()[1..])
        .all(|p| p[d] == k || SupportKnotSide::from_sign(p[d] - k) == Some(side))
        && SupportKnotSide::from_sign(r.poles()[2][d] - k) == Some(side)
    {
        Some((t, side))
    } else {
        None
    }
}
struct RootBracket {
    span: [f64; 2],
    exact: Option<f64>,
    lower: SupportKnotSide,
    upper: SupportKnotSide,
}
fn exact_or_bracket(
    c: &UvCurve,
    p: &UvCurve,
    d: usize,
    k: f64,
    bracket: [f64; 2],
) -> Option<RootBracket> {
    let b = bracket.map(|f| interp(p.axis().domain(), f));
    let left = signed(c, b[0], d, k)?;
    let right = signed(c, b[1], d, k)?;
    let m = margin(p, d, k);
    if left.abs() <= m || right.abs() <= m {
        return None;
    }
    let ls = SupportKnotSide::from_sign(left)?;
    let rs = SupportKnotSide::from_sign(right)?;
    if ls == rs {
        return None;
    }
    let mid = interp(b, 0.5);
    Some(RootBracket {
        span: b,
        exact: (signed(c, mid, d, k)? == 0.).then_some(mid),
        lower: ls,
        upper: rs,
    })
}
fn linear_root(c: &UvCurve, p: &UvCurve, d: usize, k: f64) -> Option<RootBracket> {
    let a = p.weights()[0] * (p.poles()[0][d] - k);
    let b = p.weights()[1] * (p.poles()[1][d] - k);
    let f = a / (a - b);
    if !(0. ..1.).contains(&f) || f == 0. {
        return None;
    }
    let delta = (f.min(1. - f) * 0.25).min(1e-8);
    let mut br = exact_or_bracket(c, p, d, k, [f - delta, f + delta])?;
    let t = interp(p.axis().domain(), f);
    if signed(c, t, d, k)? == 0. {
        br.exact = Some(t);
    }
    Some(br)
}
/// Extract selected native spans exactly; only confirmed original-curve
/// simple-root brackets are treated as crossings. Contacts at native knot
/// joins include the actual support side on both traversal sides.
pub(super) fn analyze(c: &UvCurve, s: &Surface, map: SpanMap<'_>) -> SupportAudit {
    let mut out = SupportAudit {
        complete: true,
        ..Default::default()
    };
    let pieces = selected_pieces(c, map);
    let selection = [map.span[0].min(map.span[1]), map.span[0].max(map.span[1])];
    let mut work = 0;
    for (axis, sa) in [
        (SupportKnotAxis::U, s.axes().0),
        (SupportKnotAxis::V, s.axes().1),
    ] {
        let d = axis.index();
        let dom = sa.domain();
        let mut knots = sa
            .knots()
            .iter()
            .copied()
            .filter(|k| dom[0] < *k && *k < dom[1])
            .collect::<Vec<_>>();
        knots.dedup();
        let min = c.poles().iter().map(|p| p[d]).fold(f64::INFINITY, f64::min);
        let max = c
            .poles()
            .iter()
            .map(|p| p[d])
            .fold(f64::NEG_INFINITY, f64::max);
        for k in knots.into_iter().filter(|k| min <= *k && *k <= max) {
            let Ok(ref pieces) = pieces else {
                unresolved(
                    &mut out,
                    map,
                    axis,
                    k,
                    selection,
                    SupportKnotUnresolvedReason::Extraction,
                );
                continue;
            };
            let mut contacts = Vec::new();
            for p in pieces {
                work += 1;
                let span = p.axis().domain();
                if work > MAX_WORK {
                    unresolved(
                        &mut out,
                        map,
                        axis,
                        k,
                        selection,
                        SupportKnotUnresolvedReason::Budget,
                    );
                    return out;
                }
                let signs: Vec<_> = p.poles().iter().map(|q| q[d] - k).collect();
                let m = margin(p, d, k);
                if signs.iter().all(|&x| x == 0.) {
                    add(
                        &mut out,
                        map,
                        event(axis, k, span, SupportKnotEventKind::Coincident, None, None),
                    );
                    continue;
                }
                if signs.iter().all(|x| *x > m) || signs.iter().all(|x| *x < -m) {
                    continue;
                }
                let p0 = signs[0];
                let p1 = *signs.last().unwrap();
                let mut endpoint = false;
                let mut bad_endpoint = false;
                for (start, val) in [(true, p0), (false, p1)] {
                    if val == 0. {
                        endpoint = true;
                        let t = if start { span[0] } else { span[1] };
                        if signed(c, t, d, k) != Some(0.) {
                            bad_endpoint = true;
                            continue;
                        }
                        let side = if start {
                            signs.iter().find(|&&x| x != 0.)
                        } else {
                            signs.iter().rev().find(|&&x| x != 0.)
                        };
                        if let Some(v) = side
                            .filter(|v| v.abs() > m)
                            .and_then(|&v| SupportKnotSide::from_sign(v))
                        {
                            let tangent = if start {
                                signs[1] == 0.
                            } else {
                                signs[signs.len() - 2] == 0.
                            };
                            contact(&mut contacts, t, start, v, tangent);
                        } else {
                            bad_endpoint = true;
                        }
                    } else if val.abs() <= m {
                        bad_endpoint = true;
                    }
                }
                if bad_endpoint {
                    unresolved(
                        &mut out,
                        map,
                        axis,
                        k,
                        span,
                        SupportKnotUnresolvedReason::NearEndpoint,
                    );
                    continue;
                }
                let positive = signs.iter().all(|&x| x >= 0.);
                let negative = signs.iter().all(|&x| x <= 0.);
                if positive || negative {
                    continue;
                }
                if endpoint {
                    unresolved(
                        &mut out,
                        map,
                        axis,
                        k,
                        span,
                        SupportKnotUnresolvedReason::EndpointAndInterior,
                    );
                    continue;
                }
                if let Some((t, side)) = quadratic_tangent(p, c, d, k) {
                    add(
                        &mut out,
                        map,
                        event(
                            axis,
                            k,
                            [t, t],
                            SupportKnotEventKind::Tangent,
                            Some(side),
                            Some(side),
                        ),
                    );
                    continue;
                }
                if p.axis().degree() == 1 {
                    if let Some(br) = linear_root(c, p, d, k) {
                        let (before, after) = sides(map, Some(br.lower), Some(br.upper));
                        let mut e = event(
                            axis,
                            k,
                            br.span,
                            SupportKnotEventKind::Crossing,
                            before,
                            after,
                        );
                        e.exact_native_parameter = br.exact;
                        add(&mut out, map, e);
                    } else {
                        unresolved(
                            &mut out,
                            map,
                            axis,
                            k,
                            span,
                            SupportKnotUnresolvedReason::Isolation,
                        );
                    }
                    continue;
                }
                let (a, b) = if d == 0 {
                    ([k, 0.], [k, 1.])
                } else {
                    ([0., k], [1., k])
                };
                match p.isolate_bezier_line_crossings(a, b) {
                    Ok(brackets) => {
                        for bracket in brackets {
                            if let Some(br) = exact_or_bracket(c, p, d, k, bracket) {
                                let (before, after) = sides(map, Some(br.lower), Some(br.upper));
                                let mut e = event(
                                    axis,
                                    k,
                                    br.span,
                                    SupportKnotEventKind::Crossing,
                                    before,
                                    after,
                                );
                                e.exact_native_parameter = br.exact;
                                add(&mut out, map, e);
                            } else {
                                unresolved(
                                    &mut out,
                                    map,
                                    axis,
                                    k,
                                    bracket.map(|f| interp(span, f)),
                                    SupportKnotUnresolvedReason::OriginalBracketMismatch,
                                );
                            }
                        }
                    }
                    Err(_) => unresolved(
                        &mut out,
                        map,
                        axis,
                        k,
                        span,
                        SupportKnotUnresolvedReason::Isolation,
                    ),
                }
            }
            for contact in contacts {
                let kind = match (contact.lower, contact.upper) {
                    (Some(a), Some(b)) if a != b => SupportKnotEventKind::Crossing,
                    (Some(_), Some(_)) if contact.lower_tangent && contact.upper_tangent => {
                        SupportKnotEventKind::Tangent
                    }
                    _ => SupportKnotEventKind::EndpointContact,
                };
                let (before, after) = sides(map, contact.lower, contact.upper);
                add(
                    &mut out,
                    map,
                    event(axis, k, [contact.t, contact.t], kind, before, after),
                );
            }
        }
    }
    out.cuts.sort_by(f64::total_cmp);
    out.cuts.dedup();
    out
}
fn continuity(s: &Surface, e: &SupportKnotEvent) -> usize {
    let a = if e.axis == SupportKnotAxis::U {
        s.axes().0
    } else {
        s.axes().1
    };
    a.degree()
        .saturating_sub(a.knots().iter().filter(|&&k| k == e.knot).count())
}
/// A requested differential check cannot claim success if a knot with
/// insufficient nominal source continuity has unresolved side events.
/// A coincident trim needs the actual retained-region inward side.
pub(super) fn require_sides(
    a: &SupportAudit,
    s: &Surface,
    order: usize,
    offset: Option<[f64; 2]>,
) -> Result<(), Failure> {
    for e in &a.events {
        if order <= continuity(s, e) {
            continue;
        }
        if e.kind == SupportKnotEventKind::Unresolved {
            return Err(Failure::unsupported(format!(
                "unresolved original support knot event at {:?}={} for requested G{order}",
                e.axis, e.knot
            )));
        }
        if e.kind == SupportKnotEventKind::Coincident
            && offset.is_none_or(|o| o[e.axis.index()] == 0.)
        {
            return Err(Failure::unsupported(format!(
                "coincident original support knot {:?}={} needs an explicit retained-region side",
                e.axis, e.knot
            )));
        }
    }
    Ok(())
}
fn step(k: f64, side: SupportKnotSide) -> f64 {
    if side == SupportKnotSide::Lower {
        k.next_down()
    } else {
        k.next_up()
    }
}
/// Evaluate original support at the actual one-sided UV coordinate for a
/// confirmed exact source event. Position-only samples remain untouched.
/// Verified nonexact brackets retain original curve samples on both strict
/// sides; no midpoint is advertised as the exact root.
pub(super) fn source_uv(
    c: &UvCurve,
    map: SpanMap<'_>,
    station: Station,
    order: usize,
    a: &SupportAudit,
    offset: Option<[f64; 2]>,
) -> Result<[f64; 2], Failure> {
    let t = map.parameter_for_jet(station, order);
    let mut uv = c.jet(t).map_err(Failure::kernel)?[0];
    if order == 0 {
        return Ok(uv);
    }
    for e in &a.events {
        let d = e.axis.index();
        let [lo, hi] = e.native_bracket;
        if e.kind == SupportKnotEventKind::Coincident && lo <= t && t <= hi {
            if let Some(side) = offset.and_then(|o| SupportKnotSide::from_sign(o[d])) {
                uv[d] = step(e.knot, side);
            }
            continue;
        }
        if e.kind == SupportKnotEventKind::Unresolved {
            continue;
        }
        if e.exact_native_parameter
            .is_some_and(|root| (fraction(map, root) - station.fraction).abs() <= FRACTION_EPS)
        {
            let chosen = match station.side {
                Side::Before => e.before.or(e.after),
                Side::After => e.after.or(e.before),
                Side::Exact => {
                    if station.fraction == 1. {
                        e.before.or(e.after)
                    } else {
                        e.after.or(e.before)
                    }
                }
            };
            if let Some(side) = chosen {
                uv[d] = step(e.knot, side);
            }
        } else if lo <= t && t <= hi && uv[d] == e.knot {
            let chosen = if station.side == Side::Before {
                e.before.or(e.after)
            } else {
                e.after.or(e.before)
            };
            if let Some(side) = chosen {
                uv[d] = step(e.knot, side);
            }
        }
    }
    Ok(uv)
}

/// Pure native query for an exact selected pcurve interval (including
/// multispan rational native curves). This does not create trim topology.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SupportKnotAuditReport {
    pub events: Vec<SupportKnotEvent>,
    pub complete: bool,
}
pub fn inspect_support_knot_events(
    c: &UvCurve,
    s: &Surface,
    span: [f64; 2],
) -> Result<SupportKnotAuditReport, Failure> {
    let domain = c.axis().domain();
    if span[0] == span[1]
        || span
            .iter()
            .any(|x| !x.is_finite() || *x < domain[0] || *x > domain[1])
    {
        return Err(Failure::invalid("support knot audit native interval"));
    }
    let a = analyze(
        c,
        s,
        SpanMap {
            axis: c.axis(),
            span,
        },
    );
    Ok(SupportKnotAuditReport {
        events: a.events,
        complete: a.complete,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn axis(p: usize, [a, b]: [f64; 2]) -> Axis {
        Axis::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
    }
    fn support() -> Surface {
        Surface::new(
            Axis::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap(),
            axis(1, [0., 1.]),
            vec![
                [0., 0., 0.],
                [0.5, 0., 0.],
                [1., 0., 0.5],
                [0., 1., 0.],
                [0.5, 1., 0.],
                [1., 1., 0.5],
            ],
            vec![1.; 6],
        )
        .unwrap()
    }
    #[test]
    fn exact_multispan_rational_crossing_brackets_and_reverse() {
        let s = support();
        let c = UvCurve::new(
            Axis::new(1, vec![2., 2., 4., 6., 6.]).unwrap(),
            vec![[0.2, 0.2], [0.8, 0.5], [0.2, 0.8]],
            vec![1., 2., 1.],
        )
        .unwrap();
        let a = inspect_support_knot_events(&c, &s, [2., 6.]).unwrap();
        let b = inspect_support_knot_events(&c, &s, [6., 2.]).unwrap();
        assert!(a.complete && b.complete);
        assert_eq!(a.events.len(), 2);
        assert_eq!(b.events.len(), 2);
        for (i, (x, y)) in a.events.iter().zip(&b.events).enumerate() {
            assert_eq!(x.kind, SupportKnotEventKind::Crossing);
            assert_eq!(x.native_bracket, y.native_bracket);
            assert_eq!(x.before, y.after);
            assert_eq!(x.after, y.before);
            let root = if i == 0 { 2. + 2. / 3. } else { 4. + 4. / 3. };
            assert!(
                x.native_bracket[0] <= root + 1e-12 && x.native_bracket[1] >= root - 1e-12,
                "{x:?}"
            );
            if x.native_bracket[0] != x.native_bracket[1] {
                let lo = c.jet(x.native_bracket[0]).unwrap()[0][0] - 0.5;
                let hi = c.jet(x.native_bracket[1]).unwrap()[0][0] - 0.5;
                assert!(lo * hi < 0.);
            }
        }
    }
    #[test]
    fn exact_native_knot_event_audits_actual_support_both_sides() {
        let s = support();
        let c = UvCurve::new(
            Axis::new(1, vec![2., 2., 4., 6., 6.]).unwrap(),
            vec![[0.2, 0.2], [0.5, 0.5], [0.8, 0.8]],
            vec![1.; 3],
        )
        .unwrap();
        for reverse in [false, true] {
            let span = if reverse { [6., 2.] } else { [2., 6.] };
            let map = SpanMap {
                axis: c.axis(),
                span,
            };
            let a = analyze(&c, &s, map);
            assert!(a.complete);
            assert_eq!(a.events.len(), 1);
            assert_eq!(a.events[0].native_bracket, [4., 4.]);
            assert_eq!(a.events[0].kind, SupportKnotEventKind::Crossing);
            let before = source_uv(
                &c,
                map,
                Station {
                    fraction: 0.5,
                    side: Side::Before,
                },
                1,
                &a,
                None,
            )
            .unwrap();
            let after = source_uv(
                &c,
                map,
                Station {
                    fraction: 0.5,
                    side: Side::After,
                },
                1,
                &a,
                None,
            )
            .unwrap();
            let jb = s.jet_ordered(before[0], before[1], 1).unwrap();
            let ja = s.jet_ordered(after[0], after[1], 1).unwrap();
            if reverse {
                assert!(jb[1][0][2] > 0.9 && ja[1][0][2].abs() < 1e-12);
            } else {
                assert!(jb[1][0][2].abs() < 1e-12 && ja[1][0][2] > 0.9);
            }
        }
    }
    #[test]
    fn tangent_coincidence_and_unresolved_have_distinct_typed_evidence() {
        let s = support();
        let c = UvCurve::new(
            axis(2, [2., 6.]),
            vec![[1., 0.], [0., 0.5], [1., 1.]],
            vec![1.; 3],
        )
        .unwrap();
        let a = inspect_support_knot_events(&c, &s, [2., 6.]).unwrap();
        assert!(a.complete && a.events.len() == 1);
        assert_eq!(a.events[0].kind, SupportKnotEventKind::Tangent);
        assert_eq!(a.events[0].native_bracket, [4., 4.]);
        assert_eq!(a.events[0].before, Some(SupportKnotSide::Upper));
        assert_eq!(a.events[0].after, Some(SupportKnotSide::Upper));
        let c = UvCurve::new(axis(1, [2., 6.]), vec![[0.5, 0.], [0.5, 1.]], vec![1.; 2]).unwrap();
        let map = SpanMap {
            axis: c.axis(),
            span: [2., 6.],
        };
        let a = analyze(&c, &s, map);
        assert!(a.complete && a.events[0].kind == SupportKnotEventKind::Coincident);
        assert!(require_sides(&a, &s, 1, None).is_err());
        require_sides(&a, &s, 2, Some([-0.1, 0.])).unwrap();
        let p = source_uv(
            &c,
            map,
            Station {
                fraction: 0.37,
                side: Side::Exact,
            },
            2,
            &a,
            Some([-0.1, 0.]),
        )
        .unwrap();
        assert_eq!(p[0], 0.5_f64.next_down());
        assert!(s.jet_ordered(p[0], p[1], 1).unwrap()[1][0][2].abs() < 1e-12);
        let c = UvCurve::new(
            axis(4, [2., 6.]),
            (0..5)
                .map(|i| [i as f64 / 4., 0.2 + i as f64 / 10.])
                .collect(),
            vec![1.; 5],
        )
        .unwrap();
        let map = SpanMap {
            axis: c.axis(),
            span: [2., 6.],
        };
        let a = analyze(&c, &s, map);
        assert!(
            !a.complete
                && a.events
                    .iter()
                    .any(|e| e.kind == SupportKnotEventKind::Unresolved)
        );
        assert!(require_sides(&a, &s, 1, None).is_err());
    }
}
