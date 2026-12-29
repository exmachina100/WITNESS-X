//! First exact proof producer for native Boolean reconstruction.
//! Shared normalized polynomial Bezier graph projection/perimeter,
//! strictly coefficient-ordered distinct original height supports.
//! No general surface/surface intersection discovery or unproved
//! classification of arbitrary freeform regions.
use super::*;
use crate::{
    graph_lens::{graph_lens_boolean, EmbeddedGraphLens, GraphLensBooleanOp},
    nurbs::Axis,
    sewing::NativeSewArc,
    trim::UvCurve,
};

fn ordered_faces<'a>(
    a: &'a EmbeddedGraphLens,
    b: &'a EmbeddedGraphLens,
) -> R<[&'a NativeSewFace; 4]> {
    let get = |body: &'a EmbeddedGraphLens, upper: bool| {
        let id = if upper {
            body.upper_face_id()
        } else {
            body.lower_face_id()
        };
        body.shell()
            .faces()
            .iter()
            .find(|f| f.id == id)
            .ok_or(NativeBooleanReconstructionError::InvalidInput)
    };
    Ok([get(a, false)?, get(a, true)?, get(b, false)?, get(b, true)?])
}
fn src(index: usize, faces: [&NativeSewFace; 4]) -> NativeBooleanSourceFace {
    NativeBooleanSourceFace {
        operand: index / 2,
        face_id: faces[index].id,
    }
}
fn coefficient_order(
    first: &NativeSewFace,
    second: &NativeSewFace,
    axis: usize,
    source: NativeBooleanSourceFace,
) -> R<(Ordering, f64)> {
    use NativeBooleanReconstructionError::*;
    let mut order = Ordering::Equal;
    let mut gap = f64::INFINITY;
    for (a, b) in first
        .region
        .surface()
        .poles()
        .iter()
        .zip(second.region.surface().poles())
    {
        let cmp = a[axis].partial_cmp(&b[axis]).ok_or(Unresolved(source))?;
        if cmp == Ordering::Equal {
            continue;
        }
        if order != Ordering::Equal && order != cmp {
            return Err(Unresolved(source));
        }
        order = cmp;
        let magnitude = (a[axis] - b[axis]).abs().next_down();
        if !magnitude.is_finite() || magnitude <= 0. {
            return Err(Unresolved(source));
        }
        gap = gap.min(magnitude);
    }
    if order == Ordering::Equal {
        return Err(Coincident(source));
    }
    Ok((order, gap))
}
/// Independent coefficient signs on the same normalized Bezout-free
/// positive Bernstein basis. Shared perimeter is lower-dimensional
/// topology only; a whole coincident support refuses rather than
/// arbitrarily assigning face ownership.
fn proven_relations(
    a: &EmbeddedGraphLens,
    b: &EmbeddedGraphLens,
) -> R<[NativeBooleanRelationEvidence; 4]> {
    use NativeBooleanReconstructionError::*;
    if a.projection_axes() != b.projection_axes() {
        return Err(IncompatibleProjection);
    }
    let faces = ordered_faces(a, b)?;
    let [x, y, z] = a.projection_axes();
    let base = faces[0].region.surface();
    let [p, q] = [base.axes().0.degree(), base.axes().1.degree()];
    for f in faces {
        let s = f.region.surface();
        if [s.axes().0.degree(), s.axes().1.degree()] != [p, q]
            || s.axes().0.pole_count() != p + 1
            || s.axes().1.pole_count() != q + 1
            || s.weights().iter().any(|w| *w != s.weights()[0])
            || s.poles().len() != base.poles().len()
        {
            return Err(IncompatibleProjection);
        }
        for (i, (a, b)) in base.poles().iter().zip(s.poles()).enumerate() {
            if a[x] != b[x] || a[y] != b[y] {
                return Err(IncompatibleProjection);
            }
            let (u, v) = (i % (p + 1), i / (p + 1));
            if (u == 0 || u == p || v == 0 || v == q) && a[z] != b[z] {
                return Err(IncompatibleBoundary);
            }
        }
    }
    let mut evidence = Vec::new();
    for index in 0..4 {
        let other = if index < 2 { 2 } else { 0 };
        let source = src(index, faces);
        let (lower_order, low_gap) = coefficient_order(faces[index], faces[other], z, source)?;
        let (upper_order, up_gap) = coefficient_order(faces[index], faces[other + 1], z, source)?;
        let location = match (lower_order, upper_order) {
            (Ordering::Greater, Ordering::Less) => NativeBooleanPartLocation::Inside,
            (Ordering::Less, Ordering::Less) | (Ordering::Greater, Ordering::Greater) => {
                NativeBooleanPartLocation::Outside
            }
            _ => return Err(Unresolved(source)),
        };
        evidence.push(NativeBooleanRelationEvidence {
            location,
            lower_order,
            upper_order,
            min_nonzero_coefficient_gap_mm: low_gap.min(up_gap),
        });
    }
    evidence.try_into().map_err(|_| InvalidInput)
}

/// Exact original dyadic rectangular UV splitter. The original full
/// NURBS supports are not refit, transformed or restricted; each piece
/// stores actual clipped line pcurves in its original native domain.
/// Only the proved common perimeter shares identities across sources;
/// every internal cut uses its own original-source namespace. Caller
/// may also supply a different already valid rectangular partition
/// through the classification entry point.
pub fn make_ordered_graph_lens_parts(
    a: &EmbeddedGraphLens,
    b: &EmbeddedGraphLens,
    divisions: [usize; 2],
) -> R<Vec<NativeBooleanSplitPart>> {
    use NativeBooleanReconstructionError::*;
    if divisions.iter().any(|n| !n.is_power_of_two() || *n > 8) {
        return Err(InvalidInput);
    }
    // Prove common boundary and no ambiguous/coincident whole faces before
    // assigning shared perimeter identities. Never discover seams by snap.
    proven_relations(a, b)?;
    let faces = ordered_faces(a, b)?;
    let mut parts = Vec::new();
    let mut vertex_ids = BTreeMap::<(usize, [usize; 2]), u64>::new();
    let mut edge_ids = BTreeMap::<(usize, [[usize; 2]; 2]), u64>::new();
    let on_boundary = |x: [usize; 2]| (0..2).any(|k| x[k] == 0 || x[k] == divisions[k]);
    let boundary_edge = |a: [usize; 2], b: [usize; 2]| {
        (0..2).any(|k| a[k] == b[k] && (a[k] == 0 || a[k] == divisions[k]))
    };
    let axis = Axis::new(1, vec![0., 0., 1., 1.]).map_err(Geometry)?;
    for (index, f) in faces.into_iter().enumerate() {
        let source = NativeBooleanSourceFace {
            operand: index / 2,
            face_id: f.id,
        };
        let (bounds, ccw) = rect(&f.region).ok_or(InvalidInput)?;
        for j in 0..divisions[1] {
            for i in 0..divisions[0] {
                let mut grid = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]];
                if !ccw {
                    grid.reverse();
                }
                let mut curves = Vec::new();
                let mut arcs = Vec::new();
                for k in 0..4 {
                    let [a, b] = [grid[k], grid[(k + 1) % 4]];
                    let native = |p: [usize; 2]| -> R<Uv> {
                        Ok([
                            affine_exact(
                                bounds[0][0],
                                bounds[0][1],
                                p[0] as f64 / divisions[0] as f64,
                            )
                            .ok_or(InvalidInput)?,
                            affine_exact(
                                bounds[1][0],
                                bounds[1][1],
                                p[1] as f64 / divisions[1] as f64,
                            )
                            .ok_or(InvalidInput)?,
                        ])
                    };
                    curves.push(
                        UvCurve::new(axis.clone(), vec![native(a)?, native(b)?], vec![1., 1.])
                            .map_err(Geometry)?,
                    );
                    let mut vertices = [0; 2];
                    for (n, v) in [a, b].into_iter().enumerate() {
                        let scope = if on_boundary(v) { 0 } else { index + 1 };
                        let next = 1 + vertex_ids.len() as u64;
                        vertices[n] = *vertex_ids.entry((scope, v)).or_insert(next);
                    }
                    let scope = if boundary_edge(a, b) { 0 } else { index + 1 };
                    let mut key = [a, b];
                    key.sort_unstable();
                    let next = 1 + edge_ids.len() as u64;
                    let edge_id = *edge_ids.entry((scope, key)).or_insert(next);
                    arcs.push(NativeSewArc { edge_id, vertices });
                }
                let face = NativeSewFace {
                    id: 1 + parts.len() as u64,
                    region: FreeTrimRegion::new(f.region.surface().clone(), curves, vec![])
                        .map_err(Geometry)?,
                    reversed: f.reversed,
                    arcs,
                };
                parts.push(NativeBooleanSplitPart { source, face });
            }
        }
    }
    Ok(parts)
}

/// Validate externally supplied exact rectangular source trims, complete
/// native UV coverage, explicit stable edge/vertex lineage and split
/// operand manifold incidence. Prove whole-part membership by strict
/// original Bernstein height ordering, not by a representative sample.
/// Since every interior of an original support has one strict relation,
/// any independently validated complete subdivision inherits that proof.
pub fn classify_ordered_graph_lens_parts(
    a: &EmbeddedGraphLens,
    b: &EmbeddedGraphLens,
    parts: &[NativeBooleanSplitPart],
    tolerance_mm: f64,
) -> R<ClassifiedNativeBooleanParts> {
    let faces = ordered_faces(a, b)?;
    let relation = proven_relations(a, b)?;
    let (arcs, coverage, split_operands) =
        validate_rectangular_partitions([a.shell(), b.shell()], parts, tolerance_mm)?;
    let classified = parts
        .iter()
        .cloned()
        .zip(arcs)
        .map(|(part, arcs)| {
            let index = (0..4)
                .find(|i| src(*i, faces) == part.source)
                .ok_or(NativeBooleanReconstructionError::UnknownSource(part.source))?;
            Ok(ClassifiedNativeBooleanPart {
                part,
                relation: relation[index],
                arcs,
            })
        })
        .collect::<R<Vec<_>>>()?;
    Ok(ClassifiedNativeBooleanParts {
        parts: classified,
        coverage,
        split_operands,
        tolerance_mm,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedReconstructedGraphBoolean {
    assembly: ReconstructedNativeBooleanShell,
    volume: [f64; 2],
    source_faces: [NativeBooleanSourceFace; 2],
}
impl EmbeddedReconstructedGraphBoolean {
    pub fn assembly(&self) -> &ReconstructedNativeBooleanShell {
        &self.assembly
    }
    pub fn shell(&self) -> &NativeTrimShell {
        self.assembly.shell()
    }
    pub fn source_faces(&self) -> [NativeBooleanSourceFace; 2] {
        self.source_faces
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    /// Exact complete verified partition of both independently certified
    /// selected full reference graphs plus actual closed native sewing.
    pub fn enclosure_verified(&self) -> bool {
        true
    }
}

/// Certify one reconstructed curved graph-lens Boolean component.
/// The generic assembly selects original classified parts and performs
/// actual manifold sewing. A separate established exact full-graph
/// Boolean certificate checks the chosen original lower/upper source
/// identities, orientation and positive volume; complete exact native
/// source coverage proves equivalence of its boundary and the actual
/// subdivided shell. Disconnected/multi-component/empty or unproved
/// cases remain explicit failures of this single-component adapter.
pub fn reconstruct_ordered_graph_lens_boolean(
    a: &EmbeddedGraphLens,
    b: &EmbeddedGraphLens,
    parts: &[NativeBooleanSplitPart],
    op: NativeBooleanOperation,
    tolerance_mm: f64,
) -> R<EmbeddedReconstructedGraphBoolean> {
    use NativeBooleanReconstructionError::*;
    let classified = classify_ordered_graph_lens_parts(a, b, parts, tolerance_mm)?;
    let assembly = reconstruct_native_boolean_shell(&classified, op, tolerance_mm)?;
    let reference_op = match op {
        NativeBooleanOperation::Union => GraphLensBooleanOp::Union,
        NativeBooleanOperation::Intersection => GraphLensBooleanOp::Intersection,
        NativeBooleanOperation::Difference => GraphLensBooleanOp::Difference,
    };
    let reference = graph_lens_boolean(a, b, reference_op, tolerance_mm).map_err(Reference)?;
    let [component] = reference.components.as_slice() else {
        return Err(NonSingleComponent);
    };
    let expected = [component.lower, component.upper].map(|s| NativeBooleanSourceFace {
        operand: s.operand,
        face_id: s.face_id,
    });
    if expected[0] == expected[1] {
        return Err(ReferenceMismatch);
    }
    for part in classified.parts() {
        let selected = assembly.face_source(part.part.face.id);
        let role = expected.iter().position(|s| *s == part.part.source);
        match (selected, role) {
            (None, None) => {}
            (Some(source), Some(role)) => {
                let id = if role == 0 {
                    component.solid.lower_face_id()
                } else {
                    component.solid.upper_face_id()
                };
                let r = component
                    .solid
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == id)
                    .ok_or(ReferenceMismatch)?;
                let f = assembly
                    .shell()
                    .faces()
                    .iter()
                    .find(|f| f.id == part.part.face.id)
                    .ok_or(ReferenceMismatch)?;
                if source.source != expected[role]
                    || f.reversed != r.reversed
                    || f.region.surface() != r.region.surface()
                {
                    return Err(ReferenceMismatch);
                }
            }
            _ => return Err(ReferenceMismatch),
        }
    }
    let volume = component.solid.volume_bounds_mm3();
    if !volume[0].is_finite()
        || !volume[1].is_finite()
        || volume[0] <= 0.
        || volume[1] < volume[0]
        || assembly.shell().euler_characteristic() != 2
        || assembly.shell().genus() != 0
    {
        return Err(ReferenceMismatch);
    }
    Ok(EmbeddedReconstructedGraphBoolean {
        assembly,
        volume,
        source_faces: expected,
    })
}
