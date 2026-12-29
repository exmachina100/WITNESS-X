//! Derive a positive transverse map for a genuinely free two-edge G1 bridge.
//! Unlike corner-map inference there are no locked synthetic rails.
use super::{along, uv, BoundaryFlow, Failure, FillOptions, GridSide};
use serde::{Deserialize, Serialize};
use witness_x::{
    boundary::EdgeMatch, network::Edge, nurbs::Surface, spline_network::TransverseMap, Point,
};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FreeBridgeMapEvidence {
    pub midpoint_original_gap_mm: f64,
    pub midpoint_source_transverse_mm: f64,
    pub chosen_scale: f64,
    pub shape_handle_factor: f64,
    pub flatness: f64,
    pub tension: f64,
    pub boundary_flow: BoundaryFlow,
    pub full_original_native_span: [f64; 2],
    pub original_reverse: bool,
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn norm(a: Point) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
fn transverse(a: Point, t: Point) -> Point {
    let d = dot(a, t);
    std::array::from_fn(|i| a[i] - d * t[i])
}
fn mid([lo, hi]: [f64; 2]) -> f64 {
    lo + (hi - lo) * 0.5
}
fn side(e: Edge) -> GridSide {
    match e {
        Edge::UMin => GridSide::UMin,
        Edge::UMax => GridSide::UMax,
        Edge::VMin => GridSide::VMin,
        Edge::VMax => GridSide::VMax,
    }
}

/// G1 is geometric; the positive handle scale can be chosen from the
/// physical separation rather than forcing a ruled seed's tangent into
/// a source tangent plane. The original face is not restricted/synthesized.
/// The later native solver still hard-locks both original edge curves and
/// independently verifies requested source-plane continuity and regularity.
pub(super) fn infer(
    seed: &Surface,
    m: &mut EdgeMatch<'_>,
    source_id: &str,
    shape: Option<&FillOptions>,
) -> Result<FreeBridgeMapEvidence, Failure> {
    let src = side(m.neighbor_edge);
    if m.order != 1
        || m.neighbor_span != along(m.neighbor, src)
        || !matches!(m.candidate_edge, Edge::VMin | Edge::VMax)
    {
        return Err(Failure::unsupported(
            "free bridge inference requires G1 and an entire original native grid edge",
        ));
    }
    if m.widths.iter().any(|w| !w.is_finite() || *w <= 0.) {
        return Err(Failure::invalid(
            "free bridge widths must be finite positive",
        ));
    }
    let [u, v] = uv(m.neighbor, src, mid(m.neighbor_span));
    let j = m.neighbor.jet_ordered(u, v, 1).map_err(Failure::kernel)?;
    let cross_u = matches!(src, GridSide::UMin | GridSide::UMax);
    let (a, b) = m.neighbor.axes();
    let range = if cross_u { a.domain() } else { b.domain() };
    let sign = if matches!(src, GridSide::UMax | GridSide::VMax) {
        1.
    } else {
        -1.
    };
    let outward = if cross_u { j[1][0] } else { j[0][1] }.map(|x| x * (range[1] - range[0]) * sign);
    let tangent = if cross_u { j[0][1] } else { j[1][0] };
    let t_len = norm(tangent);
    if !t_len.is_finite() || t_len <= 1e-12 {
        return Err(Failure::unsupported("singular original bridge tangent"));
    }
    let t = tangent.map(|x| x / t_len);
    let dist = norm(transverse(outward, t));
    let s = side(m.candidate_edge);
    let param = mid(along(seed, s));
    let [u, v] = uv(seed, s, param);
    let opposite = if s == GridSide::VMin {
        GridSide::VMax
    } else {
        GridSide::VMin
    };
    let [x, y] = uv(seed, opposite, param);
    let from = seed.jet_ordered(u, v, 0).map_err(Failure::kernel)?[0][0];
    let target = seed.jet_ordered(x, y, 0).map_err(Failure::kernel)?[0][0];
    let gap = norm(transverse(sub(target, from), t));
    let source_gap = norm(sub(from, j[0][0]));
    if !source_gap.is_finite() || source_gap > 1e-8 {
        return Err(Failure::tolerance(source_id, source_gap, 1e-8, "mm"));
    }
    if !dist.is_finite() || !gap.is_finite() || dist <= 1e-12 || gap <= 1e-12 {
        return Err(Failure::unsupported(
            "singular source cross leg or degenerate bridge clearance",
        ));
    }
    let flatness = shape.and_then(|o| o.flatness).unwrap_or(0.95);
    let tension = shape.and_then(|o| o.tension).unwrap_or(0.5);
    let flow = shape.map_or(BoundaryFlow::Natural, |o| o.boundary_flow);
    if !(0.0..=1.0).contains(&flatness) || !(0.0..=1.0).contains(&tension) {
        return Err(Failure::invalid(
            "bridge flatness and tension must be within 0..1",
        ));
    }
    if flow == BoundaryFlow::Normal && dot(outward, t).abs() > 1e-12 * norm(outward) {
        return Err(Failure::unsupported("Normal flow on a free bridge requires original source cross-leg perpendicular to the along tangent"));
    }
    // This positive handle law changes the actual native Hermite
    // geometry while preserving selected tangent planes. Flatness and
    // tension increase toward a shorter handle, closer to the ruled seed.
    let shape_handle_factor = (1. + 0.5 * (0.95 - flatness)) * (1. + 0.5 * (0.5 - tension));
    let scale = gap / dist * m.widths[1] / m.widths[0] * shape_handle_factor;
    if !(1e-3..=1e3).contains(&scale) {
        let mut f = Failure::tolerance(
            source_id,
            scale,
            if scale < 1e-3 { 1e-3 } else { 1e3 },
            "ratio",
        );
        f.message = "physical bridge map scale outside admitted positive native range".into();
        return Err(f);
    }
    m.map = TransverseMap {
        scale,
        acceleration: 0.,
        jerk: 0.,
    };
    m.shear = [0.; 2];
    Ok(FreeBridgeMapEvidence {
        midpoint_original_gap_mm: gap,
        midpoint_source_transverse_mm: dist,
        chosen_scale: scale,
        shape_handle_factor,
        flatness,
        tension,
        boundary_flow: flow,
        full_original_native_span: m.neighbor_span,
        original_reverse: m.reverse,
    })
}
