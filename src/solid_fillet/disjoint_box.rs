//! Atomic composition of independently verified, physically disjoint
//! exterior top-chain and blind circular pocket-mouth geometry.
use super::{
    fillet_blind_box_pocket_mouth, fillet_trimmed_box_top_edges, Result, SolidFilletError, SEAM,
};
use crate::{
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    shell_boolean::measure_shell,
    trim::FreeTrimRegion,
};
use std::collections::BTreeSet;

#[derive(Debug, Clone)]
pub struct DisjointBlindBoxFillet {
    original: NativeHoledTrimShell,
    shell: NativeHoledTrimShell,
    clearance: f64,
}
impl DisjointBlindBoxFillet {
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn matches_source(&self, source: &NativeHoledTrimShell) -> bool {
        self.original == *source
    }
    /// Conservative positive XY clearance between every pocket-support
    /// hull and the inset box rectangle bounding the outer blend cuts.
    pub fn minimum_xy_clearance_mm(&self) -> f64 {
        self.clearance
    }
}
#[derive(Clone, Copy)]
struct Limits {
    face: u64,
    edge: u64,
    vertex: u64,
}
fn limits(s: &NativeHoledTrimShell) -> Result<Limits> {
    let e = SolidFilletError::InvalidInput;
    Ok(Limits {
        face: s.faces().iter().map(|f| f.id).max().ok_or(e)?,
        edge: s.edges().iter().map(|e| e.id).max().ok_or(e)?,
        vertex: s
            .faces()
            .iter()
            .flat_map(|f| f.arcs.iter().flat_map(|a| a.vertices))
            .max()
            .ok_or(e)?,
    })
}
fn remap(id: u64, original: u64, new: u64) -> Result<u64> {
    if id <= original {
        Ok(id)
    } else {
        new.checked_add(id - original)
            .ok_or(SolidFilletError::InvalidInput)
    }
}
fn remap_arc(a: &mut NativeSewArc, old: Limits, new: Limits) -> Result<()> {
    a.edge_id = remap(a.edge_id, old.edge, new.edge)?;
    for v in &mut a.vertices {
        *v = remap(*v, old.vertex, new.vertex)?;
    }
    Ok(())
}
fn remap_face(f: &NativeSewFace, old: Limits, new: Limits) -> Result<NativeSewFace> {
    let mut result = f.clone();
    result.id = remap(result.id, old.face, new.face)?;
    for a in &mut result.arcs {
        remap_arc(a, old, new)?;
    }
    Ok(result)
}
/// On the same immutable original shell, construct both verified native
/// candidates, prove the entire pocket geometry disjoint from the outer
/// fillet cut, then combine their actual native trim deltas. The original
/// top face receives the outer candidate's exact exterior ring and the
/// mouth candidate's exact new hole ring. No intermediate is committed.
/// Any overlapping changed non-top face, colliding support hull, stale or
/// unsupported edge selection, or unsuccessful final manifold check
/// refuses. This is not an interacting or arbitrary chain solver.
pub fn fillet_disjoint_blind_box_chains(
    source: &NativeHoledTrimShell,
    outer_edges: &[u64],
    outer_radius: f64,
    mouth_edges: &[u64],
    mouth_radius: f64,
) -> Result<DisjointBlindBoxFillet> {
    let invalid = SolidFilletError::InvalidInput;
    let geom = SolidFilletError::Geometry;
    if outer_edges.iter().any(|e| mouth_edges.contains(e)) {
        return Err(invalid);
    }
    let outer = fillet_trimmed_box_top_edges(source, outer_edges, outer_radius)?;
    let mouth = fillet_blind_box_pocket_mouth(source, mouth_edges, mouth_radius)?;
    let upper = source
        .faces()
        .iter()
        .find(|f| f.region.loops().len() == 2)
        .ok_or(invalid)?;
    let of = outer
        .shell()
        .faces()
        .iter()
        .find(|f| f.id == upper.id)
        .ok_or(geom)?;
    let mf = mouth
        .shell()
        .faces()
        .iter()
        .find(|f| f.id == upper.id)
        .ok_or(geom)?;
    if of.region.surface() != upper.region.surface()
        || mf.region.surface() != upper.region.surface()
        || of.region.loops().len() != 2
        || mf.region.loops().len() != 2
        || of.region.loops()[1] != upper.region.loops()[1]
        || mf.region.loops()[0] != upper.region.loops()[0]
    {
        return Err(geom);
    }
    // The admitted exterior chain intersects the original top in this
    // exact inset rectangle. Every selected outer cut is outside its
    // interior footprint. Check all newly shaped pocket support control
    // hulls against the actual rectangle, not sampled boundary points.
    let exterior = &of.region.loops()[0];
    if exterior.len() != 4
        || exterior
            .iter()
            .any(|c| c.axis().degree() != 1 || c.weights() != [1., 1.])
    {
        return Err(geom);
    }
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    let world = |uv: [f64; 2]| -> Result<[f64; 3]> {
        Ok(upper
            .region
            .surface()
            .jet_ordered(uv[0], uv[1], 0)
            .map_err(|_| geom)?[0][0])
    };
    for c in exterior {
        for &uv in c.poles() {
            let p = world(uv)?;
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
    }
    let old = limits(source)?;
    let new = limits(outer.shell())?;
    let mut clearance = f64::INFINITY;
    let mut consider = |p: [f64; 3]| {
        for k in 0..2 {
            // Explicit binary64 scale allowance for the affine inset
            // evaluation, subtraction and support coordinate rounding.
            let margin = 64. * f64::EPSILON * (p[k].abs() + lo[k].abs() + hi[k].abs() + 1.);
            clearance = clearance.min(((p[k] - lo[k]).min(hi[k] - p[k]) - margin).next_down());
        }
    };
    // Recover the unchanged floor through each changed original wall's
    // preserved lower edge identity. The admitted mouth operation already
    // proves these four incidences; include its full hull in the reported
    // minimum rather than silently measuring only the new torus.
    let mut pocket_ids = BTreeSet::new();
    let mut floor_ids = BTreeSet::new();
    for f in mouth.shell().faces() {
        if f.id == upper.id {
            continue;
        }
        match source.faces().iter().find(|o| o.id == f.id) {
            None => {
                pocket_ids.insert(f.id);
            }
            Some(prev) if prev != f => {
                pocket_ids.insert(f.id);
                let lower = prev.arcs.first().ok_or(geom)?.edge_id;
                let e = source.edges().iter().find(|e| e.id == lower).ok_or(geom)?;
                let floor = e.uses.iter().find(|u| u.face_id != f.id).ok_or(geom)?;
                floor_ids.insert(floor.face_id);
            }
            _ => {}
        }
    }
    if floor_ids.len() != 1 {
        return Err(geom);
    }
    pocket_ids.extend(floor_ids);
    for f in mouth
        .shell()
        .faces()
        .iter()
        .filter(|f| pocket_ids.contains(&f.id))
    {
        for &p in f.region.surface().poles() {
            consider(p);
        }
    }
    for c in &mf.region.loops()[1] {
        for &uv in c.poles() {
            consider(world(uv)?);
        }
    }
    if !clearance.is_finite() || clearance <= SEAM {
        return Err(invalid);
    }

    // Preserve the exterior candidate's actual identities. Only fresh
    // mouth identities are allocated above its maximum, while all
    // original source face/edge/vertex IDs remain unchanged.
    let mut faces = Vec::new();
    for f in source.faces() {
        let a = outer
            .shell()
            .faces()
            .iter()
            .find(|n| n.id == f.id)
            .ok_or(geom)?;
        let b = mouth
            .shell()
            .faces()
            .iter()
            .find(|n| n.id == f.id)
            .ok_or(geom)?;
        if f.id == upper.id {
            let mut top = a.clone();
            top.region = FreeTrimRegion::new(
                f.region.surface().clone(),
                a.region.loops()[0].clone(),
                vec![b.region.loops()[1].clone()],
            )
            .map_err(|_| geom)?;
            top.arcs.truncate(a.region.loops()[0].len());
            for arc in b.arcs.iter().skip(b.region.loops()[0].len()) {
                let mut arc = *arc;
                remap_arc(&mut arc, old, new)?;
                top.arcs.push(arc);
            }
            faces.push(top);
        } else if a != f && b != f {
            return Err(invalid);
        } else if b != f {
            faces.push(remap_face(b, old, new)?);
        } else {
            faces.push(a.clone());
        }
    }
    for f in outer
        .shell()
        .faces()
        .iter()
        .filter(|f| source.faces().iter().all(|o| o.id != f.id))
    {
        faces.push(f.clone());
    }
    for f in mouth
        .shell()
        .faces()
        .iter()
        .filter(|f| source.faces().iter().all(|o| o.id != f.id))
    {
        faces.push(remap_face(f, old, new)?);
    }
    let shell =
        sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
    if shell.genus() != source.genus()
        || shell.euler_characteristic() != source.euler_characteristic()
        || outer_edges
            .iter()
            .chain(mouth_edges)
            .any(|id| shell.edges().iter().any(|e| e.id == *id))
    {
        return Err(SolidFilletError::Sewing);
    }
    let measure =
        |s: &NativeHoledTrimShell| measure_shell(s).map_err(|_| SolidFilletError::Measurement);
    let base = measure(source)?;
    let a = measure(outer.shell())?;
    let b = measure(mouth.shell())?;
    let actual = measure(&shell)?;
    let v = a.volume_mm3 + b.volume_mm3 - base.volume_mm3;
    let area = a.area_mm2 + b.area_mm2 - base.area_mm2;
    if !actual.volume_mm3.is_finite()
        || actual.volume_mm3 <= 0.
        || (actual.volume_mm3 - v).abs() > 1e-7 * v.max(1.)
        || !actual.area_mm2.is_finite()
        || (actual.area_mm2 - area).abs() > 1e-7 * area.max(1.)
    {
        return Err(SolidFilletError::Measurement);
    }
    Ok(DisjointBlindBoxFillet {
        original: source.clone(),
        shell,
        clearance,
    })
}
