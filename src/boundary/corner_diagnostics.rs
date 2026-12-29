//! Endpoint incompatibility of immutable neighboring faces, independent
//! of a proposed patch. Triangle inequalities give lower bounds on the
//! worst achievable residual for a single regular tangent plane and
//! consistently oriented world shape operator.
use crate::{
    differential::{compare_ordered, NormalAlignment},
    Error, Jet,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum CornerMismatch {
    Angular { source_gap: f64, lower_bound: f64 },
    Curvature { source_gap: f64, lower_bound: f64 },
}
pub(super) fn corner_mismatch(
    a: &Jet,
    b: &Jet,
    order: usize,
) -> Result<Option<CornerMismatch>, Error> {
    if order == 0 {
        return Ok(None);
    }
    let x = crate::cross(a[1][0], a[0][1]);
    let y = crate::cross(b[1][0], b[0][1]);
    let sign = if x.into_iter().zip(y).map(|(a, b)| a * b).sum::<f64>() < 0. {
        NormalAlignment::Opposite
    } else {
        NormalAlignment::Same
    };
    let q = compare_ordered(a, b, sign, order)?;
    if q.position_gap_mm > 1e-8 {
        return Ok(None);
    }
    let angle = q.normal_angle_deg.ok_or(Error::Singular)?;
    if angle > 0.2 {
        return Ok(Some(CornerMismatch::Angular {
            source_gap: angle,
            lower_bound: angle * 0.5,
        }));
    }
    // Near-parallel source normals imply a common orientation choice
    // for any candidate meeting both 0.1-degree tangent constraints.
    // World shape tensors then obey the same norm triangle inequality.
    if order >= 2 {
        let shape = q.shape_operator_gap.ok_or(Error::Singular)?;
        if shape > 2e-7 {
            return Ok(Some(CornerMismatch::Curvature {
                source_gap: shape,
                lower_bound: shape * 0.5,
            }));
        }
    }
    Ok(None)
}

/// Original selected span endpoint evaluated from its own restricted
/// side, including a source knot coincident with the half-span endpoint.
pub(super) fn edge_endpoint_jet(
    m: &super::EdgeMatch<'_>,
    f: f64,
    order: usize,
) -> Result<Jet, Error> {
    use crate::{network::Edge, refine::restrict_surface};
    let (u, v) = m.neighbor.axes();
    let mut rect = [u.domain(), v.domain()];
    let k = usize::from(matches!(m.neighbor_edge, Edge::UMin | Edge::UMax));
    rect[k] = m.neighbor_span;
    let selected = restrict_surface(m.neighbor, rect)?;
    let t = m.neighbor_span[usize::from((f == 1.) ^ m.reverse)];
    let (u, v) = selected.axes();
    let [a, b] = match m.neighbor_edge {
        Edge::UMin => [u.domain()[0], t],
        Edge::UMax => [u.domain()[1], t],
        Edge::VMin => [t, v.domain()[0]],
        Edge::VMax => [t, v.domain()[1]],
    };
    selected.jet_ordered(a, b, order)
}
