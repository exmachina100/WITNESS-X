//! Regularized native Boolean operations for globally ordered graph lenses.
//! Construct real, independently certified components; do not pretend an
//! edge-contacting component collection is a single manifold solid.
use super::{certify_graph_lens, degree, EmbeddedGraphLens, GraphLensError, Positive};
use crate::sewing::{sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace};
use std::cmp::Ordering;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GraphLensBooleanOp {
    Union,
    Intersection,
    Difference,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GraphLensSourceFace {
    /// 0 = first operand, 1 = second operand.
    pub operand: usize,
    pub face_id: u64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphLensBooleanComponent {
    pub solid: EmbeddedGraphLens,
    pub lower: GraphLensSourceFace,
    pub upper: GraphLensSourceFace,
}
#[derive(Clone, Debug, PartialEq)]
pub struct GraphLensBooleanResult {
    /// Components ordered from low to high in the common height axis.
    /// Interiors are disjoint. Components may touch on the perimeter.
    pub components: Vec<GraphLensBooleanComponent>,
    /// Conservative flag: a pair of components is not proved strictly
    /// separated on the entire perimeter. Do not merge their topology.
    pub boundary_contact_possible: bool,
    /// Outward-rounded sum of the positive-volume components.
    pub volume_bounds_mm3: [f64; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub enum GraphLensBooleanError {
    InvalidInput,
    IncompatibleProjection,
    IndeterminateOrder {
        first: GraphLensSourceFace,
        second: GraphLensSourceFace,
    },
    OutputSewing(NativeSewError),
    OutputProof(GraphLensError),
    NumericRange,
}
pub(super) fn source(i: usize, f: &NativeSewFace) -> GraphLensSourceFace {
    GraphLensSourceFace {
        operand: i / 2,
        face_id: f.id,
    }
}
fn face(s: &EmbeddedGraphLens, upper: bool) -> Result<&NativeSewFace, GraphLensBooleanError> {
    let id = if upper {
        s.upper_face_id()
    } else {
        s.lower_face_id()
    };
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .ok_or(GraphLensBooleanError::InvalidInput)
}
// A same-sign Bernstein coefficient difference proves strict ordering
// throughout the open rectangle if any coefficient differs, and weak
// ordering on its closure. Mixed signs do not establish an order.
fn compare(a: &NativeSewFace, b: &NativeSewFace, z: usize) -> Option<Ordering> {
    let mut order = Ordering::Equal;
    for (p, q) in a
        .region
        .surface()
        .poles()
        .iter()
        .zip(b.region.surface().poles())
    {
        let cmp = p[z].partial_cmp(&q[z])?;
        if cmp != Ordering::Equal {
            if order != Ordering::Equal && cmp != order {
                return None;
            }
            order = cmp;
        }
    }
    Some(order)
}
fn new_face(
    f: &NativeSewFace,
    source_upper: bool,
    output_upper: bool,
) -> Result<NativeSewFace, GraphLensBooleanError> {
    let surface = f.region.surface();
    let [u0, u1] = surface.axes().0.domain();
    let [v0, v1] = surface.axes().1.domain();
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let arcs = f.region.loops()[0]
        .iter()
        .map(|c| {
            let i = corners
                .iter()
                .position(|x| x == &c.poles()[0])
                .ok_or(GraphLensBooleanError::InvalidInput)?;
            let j = corners
                .iter()
                .position(|x| x == &c.poles()[1])
                .ok_or(GraphLensBooleanError::InvalidInput)?;
            let side = if (i + 1) % 4 == j { i } else { j };
            Ok(NativeSewArc {
                edge_id: 10 + side as u64,
                vertices: [100 + i as u64, 100 + j as u64],
            })
        })
        .collect::<Result<Vec<_>, GraphLensBooleanError>>()?;
    Ok(NativeSewFace {
        id: if output_upper { 2 } else { 1 },
        region: f.region.clone(),
        reversed: f.reversed ^ (source_upper != output_upper),
        arcs,
    })
}
/// Regularized union/intersection/A-minus-B for already certified graph
/// lenses over exactly the same normalized separable projection. Compare
/// all four original height fields using coefficient signs. If the global
/// order is not proved, refuse instead of hiding a crossing. Each retained
/// graph interval must independently sew and certify as an actual native
/// embedded lens; unsupported new boundaries therefore refuse atomically.
/// Lower-dimensional-only intersections disappear under regularization.
pub fn graph_lens_boolean(
    a: &EmbeddedGraphLens,
    b: &EmbeddedGraphLens,
    op: GraphLensBooleanOp,
    tolerance_mm: f64,
) -> Result<GraphLensBooleanResult, GraphLensBooleanError> {
    if !tolerance_mm.is_finite() || !(0. < tolerance_mm && tolerance_mm <= 0.01) {
        return Err(GraphLensBooleanError::InvalidInput);
    }
    if a.projection_axes() != b.projection_axes() {
        return Err(GraphLensBooleanError::IncompatibleProjection);
    }
    let faces = [
        face(a, false)?,
        face(a, true)?,
        face(b, false)?,
        face(b, true)?,
    ];
    let (spans, boundary_contact_possible) = ordered_graph_spans(faces, a.projection_axes(), op)?;
    let mut components = Vec::new();
    let mut total = Positive::exact(0.);
    for &[lo, hi] in &spans {
        let lower = new_face(faces[lo], lo % 2 == 1, false)?;
        let upper = new_face(faces[hi], hi % 2 == 1, true)?;
        let shell = sew_closed_native_trim_shell(&[lower, upper], tolerance_mm)
            .map_err(GraphLensBooleanError::OutputSewing)?;
        let solid = certify_graph_lens(&shell, a.projection_axes())
            .map_err(GraphLensBooleanError::OutputProof)?;
        let [l, h] = solid.volume_bounds_mm3();
        total = total.add(Positive { lo: l, hi: h });
        components.push(GraphLensBooleanComponent {
            solid,
            lower: source(lo, faces[lo]),
            upper: source(hi, faces[hi]),
        });
    }
    if !total.lo.is_finite() || !total.hi.is_finite() || (!components.is_empty() && total.lo <= 0.)
    {
        return Err(GraphLensBooleanError::NumericRange);
    }
    Ok(GraphLensBooleanResult {
        components,
        boundary_contact_possible,
        volume_bounds_mm3: [total.lo, total.hi],
    })
}

/// Coefficient-proven interval order and regularization on one exact
/// common projection. Shared by lens and six-face slab constructors;
/// geometry-specific enclosure proof remains in the calling solid type.
pub(super) fn ordered_graph_spans(
    faces: [&NativeSewFace; 4],
    axes: [usize; 3],
    op: GraphLensBooleanOp,
) -> Result<(Vec<[usize; 2]>, bool), GraphLensBooleanError> {
    let [x, y, z] = axes;
    let base = faces[0].region.surface();
    let [p, q] = degree(base).map_err(|_| GraphLensBooleanError::IncompatibleProjection)?;
    for f in &faces[1..] {
        let s = f.region.surface();
        if degree(s).ok() != Some([p, q])
            || base
                .poles()
                .iter()
                .zip(s.poles())
                .any(|(a, b)| a[x] != b[x] || a[y] != b[y])
        {
            return Err(GraphLensBooleanError::IncompatibleProjection);
        }
    }
    let mut rank = [0usize; 4];
    for i in 0..4 {
        for j in i + 1..4 {
            match compare(faces[i], faces[j], z).ok_or(
                GraphLensBooleanError::IndeterminateOrder {
                    first: source(i, faces[i]),
                    second: source(j, faces[j]),
                },
            )? {
                Ordering::Less => rank[j] += 1,
                Ordering::Greater => rank[i] += 1,
                Ordering::Equal => {}
            }
        }
    }
    let lesser = |i: usize, j: usize| if rank[i] <= rank[j] { i } else { j };
    let greater = |i: usize, j: usize| if rank[i] >= rank[j] { i } else { j };
    let overlap_lo = greater(0, 2);
    let overlap_hi = lesser(1, 3);
    let mut spans: Vec<[usize; 2]> = Vec::new();
    use GraphLensBooleanOp::*;
    match op {
        Intersection => {
            if rank[overlap_lo] < rank[overlap_hi] {
                spans.push([overlap_lo, overlap_hi]);
            }
        }
        Union => {
            if rank[overlap_lo] <= rank[overlap_hi] {
                spans.push([lesser(0, 2), greater(1, 3)]);
            } else if rank[0] < rank[2] {
                spans.extend([[0, 1], [2, 3]]);
            } else {
                spans.extend([[2, 3], [0, 1]]);
            }
        }
        Difference => {
            if rank[overlap_lo] >= rank[overlap_hi] {
                spans.push([0, 1]);
            } else {
                if rank[0] < rank[2] {
                    spans.push([0, 2]);
                }
                if rank[3] < rank[1] {
                    spans.push([3, 1]);
                }
            }
        }
    }
    let boundary_contact_possible = spans.windows(2).any(|w| {
        let low = faces[w[0][1]].region.surface();
        let high = faces[w[1][0]].region.surface();
        for j in 0..=q {
            for i in 0..=p {
                if i == 0 || i == p || j == 0 || j == q {
                    let k = j * (p + 1) + i;
                    if low.poles()[k][z] >= high.poles()[k][z] {
                        return true;
                    }
                }
            }
        }
        false
    });
    Ok((spans, boundary_contact_possible))
}
