//! Closed bounded equal-radius orthogonal saddle from exact original
//! cylinder supports and complete regular rolling branch network.
//! No generic selected-edge, arbitrary unequal-radius, or interacting
//! fillet claim; the whole simultaneous symmetric saddle is the profile.
use super::*;
use crate::{
    brep_boolean::NativeBooleanOperation,
    sewing::{
        sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewError,
        NativeSewFace,
    },
    shell_boolean::{
        boolean_shells_flush, measure_shell, NativeSolid, ShellBooleanError, ShellBooleanOptions,
        ShellMeasure,
    },
    trim::FreeTrimRegion,
};
use std::collections::BTreeMap;

#[derive(Clone, Debug)]
pub enum OrthogonalSaddleSolidError {
    Support(OrthogonalSaddleError),
    UnsupportedProfile,
    OriginalBoolean(ShellBooleanError),
    OriginalSew(NativeSewError),
    SourceIdentity,
    Trim {
        operand: usize,
        source_face: u64,
        error: crate::Error,
    },
    Geometry,
    Sewing(NativeSewError),
    Topology,
    Measurement,
}
type SResult<T> = std::result::Result<T, OrthogonalSaddleSolidError>;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SaddleOriginalIdentity {
    pub operand: usize,
    pub original_id: u64,
}
#[derive(Clone, Debug)]
pub struct OrthogonalSaddleSolidFillet {
    shell: NativeHoledTrimShell,
    unfilleted: NativeSolid,
    source_faces: BTreeMap<u64, SaddleOriginalIdentity>,
    source_edges: BTreeMap<u64, SaddleOriginalIdentity>,
    measure: ShellMeasure,
    max_shared_uv_roundoff: f64,
}
impl OrthogonalSaddleSolidFillet {
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn unfilleted(&self) -> &NativeSolid {
        &self.unfilleted
    }
    pub fn original_face(&self, id: u64) -> Option<SaddleOriginalIdentity> {
        self.source_faces.get(&id).copied()
    }
    pub fn original_edge(&self, id: u64) -> Option<SaddleOriginalIdentity> {
        self.source_edges.get(&id).copied()
    }
    pub fn measure(&self) -> ShellMeasure {
        self.measure
    }
    pub fn max_shared_uv_roundoff(&self) -> f64 {
        self.max_shared_uv_roundoff
    }
}
fn err<T>(_: T) -> OrthogonalSaddleSolidError {
    OrthogonalSaddleSolidError::Geometry
}
fn arc(id: u64, a: u64, b: u64) -> NativeSewArc {
    NativeSewArc {
        edge_id: id,
        vertices: [a, b],
    }
}
fn ns(op: usize, id: u64) -> u64 {
    op as u64 * 1000 + id
}
fn namespaced(op: usize, a: NativeSewArc) -> NativeSewArc {
    arc(
        ns(op, a.edge_id),
        ns(op, a.vertices[0]),
        ns(op, a.vertices[1]),
    )
}
fn line2(a: [f64; 2], b: [f64; 2]) -> SResult<UvCurve> {
    UvCurve::new(axis(1).map_err(err)?, vec![a, b], vec![1.; 2]).map_err(err)
}
fn reverse_curve(c: &UvCurve) -> SResult<UvCurve> {
    // Every source/ribbon boundary is Bezier on [0,1].
    if c.axis().domain() != [0., 1.] || c.poles().len() != c.axis().degree() + 1 {
        return Err(OrthogonalSaddleSolidError::Geometry);
    }
    UvCurve::new(
        c.axis().clone(),
        c.poles().iter().rev().copied().collect(),
        c.weights().iter().rev().copied().collect(),
    )
    .map_err(err)
}
fn reverse_arc(a: NativeSewArc) -> NativeSewArc {
    arc(a.edge_id, a.vertices[1], a.vertices[0])
}
fn node_vertex(h: usize) -> u64 {
    10000 + (h % 2) as u64
}
fn cv(h: usize, j: usize, side: usize) -> u64 {
    if j == 5 {
        return node_vertex(h);
    }
    11000
        + (h / 2) as u64 * 100
        + if j == 0 {
            side as u64
        } else {
            10 + (h % 2) as u64 * 10 + j as u64 * 2 + side as u64
        }
}
fn ce(h: usize, i: usize, side: usize) -> u64 {
    20000 + h as u64 * 20 + i as u64 * 2 + side as u64
}
fn te(h: usize, j: usize) -> u64 {
    22000
        + (h / 2) as u64 * 100
        + if j == 0 {
            0
        } else {
            10 + (h % 2) as u64 * 10 + j as u64
        }
}
fn ge(op: usize, axial: usize, cardinal: u64) -> u64 {
    23000 + op as u64 * 100 + axial as u64 * 10 + cardinal
}
fn outward(surface: &Surface, center: &IsoCurve, u: f64, v: f64) -> SResult<bool> {
    let j = surface.jet_ordered(u, v, 1).map_err(err)?;
    let center = center.jet(u).map_err(err)?[0];
    let n = cross(j[1][0], j[0][1]);
    let dot: f64 = n
        .into_iter()
        .zip(std::array::from_fn::<_, 3, _>(|i| center[i] - j[0][0][i]))
        .map(|(a, b)| a * b)
        .sum();
    if !dot.is_finite() || dot == 0. {
        return Err(OrthogonalSaddleSolidError::Geometry);
    }
    Ok(dot < 0.)
}
type Chain = Vec<(UvCurve, NativeSewArc)>;
fn reverse_chain(c: &Chain) -> SResult<Chain> {
    c.iter()
        .rev()
        .map(|(p, a)| Ok((reverse_curve(p)?, reverse_arc(*a))))
        .collect()
}
/// Shared analytic source station is represented by two independently
/// formed Bernstein gauges. Region rings require bit-identical endpoints,
/// so use one shared binary64 value. Only roundoff-sized discrepancies
/// within the existing mathematical unit chart are admitted. Every
/// resulting *actual* pcurve is then whole-lift validated by native sewing.
fn endpoint(c: &mut UvCurve, index: usize, value: [f64; 2], max: &mut f64) -> SResult<()> {
    let mut poles = c.poles().to_vec();
    let j = if index == 0 { 0 } else { poles.len() - 1 };
    let delta = (poles[j][0] - value[0])
        .abs()
        .max((poles[j][1] - value[1]).abs());
    if !delta.is_finite() || delta > 64. * f64::EPSILON {
        return Err(OrthogonalSaddleSolidError::SourceIdentity);
    }
    *max = max.max(delta);
    poles[j] = value;
    *c = UvCurve::new(c.axis().clone(), poles, c.weights().to_vec()).map_err(err)?;
    Ok(())
}
fn contact_chain(h: usize, b: &OrthogonalSaddleHalfBranch, side: usize) -> SResult<(Chain, f64)> {
    // These are duplicate representations of the exact same original
    // analytic half-angle station, never a geometric nearest-point join.
    let ids = b
        .middle
        .first()
        .ok_or(OrthogonalSaddleSolidError::SourceIdentity)?
        .source_face_ids();
    let end_q = (1. - b.node.node_sector_span()) / (1. + b.node.node_sector_span());
    if b.middle.len() != 4
        || b.middle[0].half_angle_range()[0] != 0.
        || b.middle[3].half_angle_range()[1] != end_q
        || b.middle.iter().any(|m| m.source_face_ids() != ids)
        || b.node.source_face_ids() != ids
        || b.middle
            .windows(2)
            .any(|m| m[0].half_angle_range()[1] != m[1].half_angle_range()[0])
    {
        return Err(OrthogonalSaddleSolidError::SourceIdentity);
    }
    let mut out = Vec::with_capacity(5);
    for (i, m) in b.middle.iter().enumerate() {
        out.push((
            m.source_contact_pcurves()[side].clone(),
            arc(ce(h, i, side), cv(h, i, side), cv(h, i + 1, side)),
        ));
    }
    out.push((
        reverse_curve(&b.node.source_contact_pcurves()[side])?,
        arc(ce(h, 4, side), cv(h, 4, side), cv(h, 5, side)),
    ));
    let forward = b.middle[0].source_face_ids()[side] % 2 == 1;
    let mut max = 0_f64;
    let mut first = out[0].0.poles()[0];
    first[0] = if forward { 0. } else { 1. };
    endpoint(&mut out[0].0, 0, first, &mut max)?;
    for i in 1..out.len() {
        let joint = *out[i - 1]
            .0
            .poles()
            .last()
            .ok_or(OrthogonalSaddleSolidError::Geometry)?;
        endpoint(&mut out[i].0, 0, joint, &mut max)?;
    }
    let last = out.last_mut().ok_or(OrthogonalSaddleSolidError::Geometry)?;
    let mut p = *last
        .0
        .poles()
        .last()
        .ok_or(OrthogonalSaddleSolidError::Geometry)?;
    p[0] = if forward { 1. } else { 0. };
    endpoint(&mut last.0, 1, p, &mut max)?;
    Ok((if forward { out } else { reverse_chain(&out)? }, max))
}
fn end(c: &UvCurve, at: f64) -> SResult<[f64; 2]> {
    if at == 0. {
        c.poles().first().copied()
    } else {
        c.poles().last().copied()
    }
    .ok_or(OrthogonalSaddleSolidError::Geometry)
}
fn put_edge(
    map: &mut BTreeMap<u64, SaddleOriginalIdentity>,
    id: u64,
    source: SaddleOriginalIdentity,
) -> SResult<()> {
    if map.insert(id, source).is_some_and(|old| old != source) {
        return Err(OrthogonalSaddleSolidError::SourceIdentity);
    }
    Ok(())
}

/// Exact all-saddle fillet of the admitted symmetric finite centered
/// equal-radius perpendicular cylinders. Actual original native Union is
/// performed first and its provenance checked. The four original caps
/// and 16 original-support side pieces are retained; only the contact
/// boundaries and intervening rolling surfaces are replaced. Closed
/// topology, paired seam evidence, analytic radial/ellipse separation,
/// and positive measured volume are mandatory.
pub fn fillet_orthogonal_equal_cylinder_saddle(
    z: &EmbeddedNativeCylinder,
    x: &WorldXNativeCylinder,
    rho: f64,
    tol: f64,
) -> SResult<OrthogonalSaddleSolidFillet> {
    let zs = z.spec();
    let xs = x.source().spec();
    if zs.z_mm != xs.z_mm || zs.z_mm[0] != -zs.z_mm[1] {
        return Err(OrthogonalSaddleSolidError::UnsupportedProfile);
    }
    let network = build_orthogonal_equal_cylinder_saddle_branch_network(z, x, rho, tol)
        .map_err(OrthogonalSaddleSolidError::Support)?;
    let operands = [
        sew_closed_native_region_shell(z.shell().faces(), tol)
            .map_err(OrthogonalSaddleSolidError::OriginalSew)?,
        sew_closed_native_region_shell(x.shell().faces(), tol)
            .map_err(OrthogonalSaddleSolidError::OriginalSew)?,
    ];
    let unfilleted = boolean_shells_flush(
        &operands[0],
        &operands[1],
        NativeBooleanOperation::Union,
        ShellBooleanOptions::default(),
    )
    .map_err(OrthogonalSaddleSolidError::OriginalBoolean)?;
    let [old_union] = unfilleted.shells() else {
        return Err(OrthogonalSaddleSolidError::SourceIdentity);
    };
    if old_union.genus() != 0 || old_union.euler_characteristic() != 2 {
        return Err(OrthogonalSaddleSolidError::SourceIdentity);
    }
    for f in old_union.faces() {
        let origin = unfilleted
            .face_source(0, f.id)
            .ok_or(OrthogonalSaddleSolidError::SourceIdentity)?;
        let source = operands[origin.operand]
            .faces()
            .iter()
            .find(|f| f.id == origin.face_id)
            .ok_or(OrthogonalSaddleSolidError::SourceIdentity)?;
        if source.region.surface() != f.region.surface() || source.reversed != f.reversed {
            return Err(OrthogonalSaddleSolidError::SourceIdentity);
        }
    }
    let mut faces = Vec::with_capacity(60);
    let mut source_faces = BTreeMap::new();
    let mut source_edges = BTreeMap::new();
    let mut max_shared_uv_roundoff = 0_f64;
    // Original caps and cap-loop identities, namespaced only to distinguish operands.
    for (op, operand) in operands.iter().enumerate() {
        for old in operand.faces().iter().filter(|f| f.id >= 5) {
            let mut new = old.clone();
            new.id = ns(op, old.id);
            new.arcs = old.arcs.iter().map(|a| namespaced(op, *a)).collect();
            source_faces.insert(
                new.id,
                SaddleOriginalIdentity {
                    operand: op,
                    original_id: old.id,
                },
            );
            for a in &old.arcs {
                put_edge(
                    &mut source_edges,
                    ns(op, a.edge_id),
                    SaddleOriginalIdentity {
                        operand: op,
                        original_id: a.edge_id,
                    },
                )?;
            }
            faces.push(new);
        }
    }
    // One original-support lateral face for every quarter and axial sign.
    for (h, b) in network.halves.iter().enumerate() {
        for (op, operand) in operands.iter().enumerate() {
            let id = b.middle[0].source_face_ids()[op];
            let old = operand
                .faces()
                .iter()
                .find(|f| f.id == id)
                .ok_or(OrthogonalSaddleSolidError::SourceIdentity)?;
            let axial = usize::from(if op == 0 {
                b.signs[2] > 0
            } else {
                b.signs[0] > 0
            });
            let new_id = 2000 + op as u64 * 100 + axial as u64 * 10 + id;
            let (chain, adjustment) = contact_chain(h, b, op)?;
            max_shared_uv_roundoff = max_shared_uv_roundoff.max(adjustment);
            let (first, first_arc) = chain.first().ok_or(OrthogonalSaddleSolidError::Topology)?;
            let (last, last_arc) = chain.last().ok_or(OrthogonalSaddleSolidError::Topology)?;
            let u0 = end(first, 0.)?;
            let u1 = end(last, 1.)?;
            let a0 = first_arc.vertices[0];
            let a1 = last_arc.vertices[1];
            let start_card = id - 1;
            let end_card = id % 4;
            let ge0 = ge(op, axial, start_card);
            let ge1 = ge(op, axial, end_card);
            put_edge(
                &mut source_edges,
                ge0,
                SaddleOriginalIdentity {
                    operand: op,
                    original_id: old.arcs[3].edge_id,
                },
            )?;
            put_edge(
                &mut source_edges,
                ge1,
                SaddleOriginalIdentity {
                    operand: op,
                    original_id: old.arcs[1].edge_id,
                },
            )?;
            let mut ring = Vec::with_capacity(8);
            let mut arcs = Vec::with_capacity(8);
            let original = &old.region.loops()[0];
            if axial == 1 {
                for (p, a) in &chain {
                    ring.push(p.clone());
                    arcs.push(*a);
                }
                let cap = namespaced(op, old.arcs[2]);
                ring.push(line2(u1, end(&original[2], 0.)?)?);
                arcs.push(arc(ge1, a1, cap.vertices[0]));
                ring.push(original[2].clone());
                arcs.push(cap);
                ring.push(line2(end(&original[2], 1.)?, u0)?);
                arcs.push(arc(ge0, cap.vertices[1], a0));
            } else {
                let cap = namespaced(op, old.arcs[0]);
                ring.push(original[0].clone());
                arcs.push(cap);
                ring.push(line2(end(&original[0], 1.)?, u1)?);
                arcs.push(arc(ge1, cap.vertices[1], a1));
                for (p, a) in reverse_chain(&chain)? {
                    ring.push(p);
                    arcs.push(a);
                }
                ring.push(line2(u0, end(&original[0], 0.)?)?);
                arcs.push(arc(ge0, a0, cap.vertices[0]));
            }
            let region = FreeTrimRegion::new(old.region.surface().clone(), ring, vec![]).map_err(
                |error| OrthogonalSaddleSolidError::Trim {
                    operand: op,
                    source_face: id,
                    error,
                },
            )?;
            source_faces.insert(
                new_id,
                SaddleOriginalIdentity {
                    operand: op,
                    original_id: id,
                },
            );
            faces.push(NativeSewFace {
                id: new_id,
                region,
                reversed: old.reversed,
                arcs,
            });
        }
        // Four ordinary rectangular rolling pieces along this half branch.
        for (i, m) in b.middle.iter().enumerate() {
            let ring = vec![
                line2([0., 0.], [1., 0.])?,
                line2([1., 0.], [1., 1.])?,
                line2([1., 1.], [0., 1.])?,
                line2([0., 1.], [0., 0.])?,
            ];
            let arcs = vec![
                arc(ce(h, i, 0), cv(h, i, 0), cv(h, i + 1, 0)),
                arc(te(h, i + 1), cv(h, i + 1, 0), cv(h, i + 1, 1)),
                arc(ce(h, i, 1), cv(h, i + 1, 1), cv(h, i, 1)),
                arc(te(h, i), cv(h, i, 1), cv(h, i, 0)),
            ];
            let region = FreeTrimRegion::new(m.surface().clone(), ring, vec![]).map_err(err)?;
            faces.push(NativeSewFace {
                id: 3000 + h as u64 * 10 + i as u64,
                region,
                reversed: outward(m.surface(), m.center_curve(), 0.5, 0.5)?,
                arcs,
            });
        }
        // A regular triangular node piece: no collapsed transverse edge.
        let i = 4;
        let region = b.node.region().clone();
        let v = b.node.patch_contact_pcurves()[1].jet(0.5).map_err(err)?[0][1] * 0.5;
        let reversed = outward(region.surface(), b.node.center_curve(), 0.5, v)?;
        let arcs = vec![
            arc(ce(h, i, 0), cv(h, 5, 0), cv(h, i, 0)),
            arc(te(h, i), cv(h, i, 0), cv(h, i, 1)),
            arc(ce(h, i, 1), cv(h, i, 1), cv(h, 5, 1)),
        ];
        faces.push(NativeSewFace {
            id: 3000 + h as u64 * 10 + i as u64,
            region,
            reversed,
            arcs,
        });
    }
    let shell =
        sew_closed_native_region_shell(&faces, tol).map_err(OrthogonalSaddleSolidError::Sewing)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (60, 148, 90, 2, 0)
    {
        return Err(OrthogonalSaddleSolidError::Topology);
    }
    let measure = measure_shell(&shell).map_err(|_| OrthogonalSaddleSolidError::Measurement)?;
    if !measure.volume_mm3.is_finite()
        || measure.volume_mm3 <= unfilleted.measure().volume_mm3
        || !measure.area_mm2.is_finite()
        || measure.area_mm2 <= 0.
    {
        return Err(OrthogonalSaddleSolidError::Measurement);
    }
    Ok(OrthogonalSaddleSolidFillet {
        shell,
        unfilleted,
        source_faces,
        source_edges,
        measure,
        max_shared_uv_roundoff,
    })
}
